import os, math, json, requests, duckdb
import numpy as np
import pandas as pd

os.makedirs('/workspace/lineageguard/lineageguard_v/pdbs', exist_ok=True)

ESSENTIAL_GENES = {'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1'}
LOF_GENES = {'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'}
TARGET_GENES = sorted(ESSENTIAL_GENES | LOF_GENES)
genes_sql = ",".join(f"'{g}'" for g in TARGET_GENES)

con = duckdb.connect()
con.execute("SET threads TO 8;")
con.execute("SET memory_limit = '10GB';")

# 1. Recompute phylo_features.parquet properly including MINOR_MUTATION
q_df = con.execute("""
    SELECT SUBLINEAGE, COUNT(*) AS n_sub
    FROM '/workspace/lineageguard/.firecrawl/GENOMES.parquet'
    WHERE SUBLINEAGE IS NOT NULL
    GROUP BY SUBLINEAGE
""").df()
total_genomes = int(q_df['n_sub'].sum())
q_map = dict(zip(q_df['SUBLINEAGE'], q_df['n_sub'] / total_genomes))

sub_counts = con.execute(f"""
    SELECT
        m.GENE,
        CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END AS MUTATION,
        g.SUBLINEAGE,
        COUNT(DISTINCT m.UNIQUEID) AS n_v_s
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND regexp_matches(CASE WHEN m.IS_MINOR THEN COALESCE(m.MINOR_MUTATION,'') ELSE COALESCE(m.MUTATION,'') END, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, 1, 1) != substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, length(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END), 1)
    GROUP BY 1, 2, 3
""").df()

minor_counts = con.execute(f"""
    SELECT
        m.GENE,
        CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END AS MUTATION,
        COUNT(DISTINCT m.UNIQUEID) AS N_v,
        COUNT(DISTINCT CASE WHEN NOT m.IS_MINOR THEN m.UNIQUEID END) AS N_v_major,
        COUNT(DISTINCT CASE WHEN m.IS_MINOR AND m.FRS >= 0.10 AND m.FRS < 0.75 THEN m.UNIQUEID END) AS n_hetero_all,
        COUNT(DISTINCT CASE WHEN m.IS_MINOR AND m.FRS >= 0.10 AND m.FRS < 0.75 AND g.N_LINEAGES = 1 THEN m.UNIQUEID END) AS n_hetero_unmixed,
        COUNT(DISTINCT CASE WHEN g.N_LINEAGES = 1 THEN m.UNIQUEID END) AS N_v_unmixed
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND regexp_matches(CASE WHEN m.IS_MINOR THEN COALESCE(m.MINOR_MUTATION,'') ELSE COALESCE(m.MUTATION,'') END, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, 1, 1) != substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, length(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END), 1)
    GROUP BY 1, 2
""").df()

M_PRIOR = 5.0
gene_rates_all = minor_counts.groupby('GENE').apply(lambda d: d['n_hetero_all'].sum() / max(d['N_v'].sum(), 1), include_groups=False).to_dict()
gene_rates_unm = minor_counts.groupby('GENE').apply(lambda d: d['n_hetero_unmixed'].sum() / max(d['N_v_unmixed'].sum(), 1), include_groups=False).to_dict()
glob_all = minor_counts['n_hetero_all'].sum() / max(minor_counts['N_v'].sum(), 1)
glob_unm = minor_counts['n_hetero_unmixed'].sum() / max(minor_counts['N_v_unmixed'].sum(), 1)

eps = 1e-6
m_rar = 5
def compute_phylo_row(grp):
    counts = grp['n_v_s'].to_numpy(dtype=np.int64)
    subs = grp['SUBLINEAGE'].to_numpy()
    N = int(counts.sum())
    K = len(counts)
    p = counts / N
    cmax = float(p.max())
    H = float(-np.sum(p * np.log(p + 1e-15)))
    H_norm = H / math.log(min(N, len(q_map))) if N > 1 else 0.0
    if N >= m_rar:
        comb_N_m = math.comb(N, m_rar)
        exp_k = sum(1.0 - (math.comb(N - int(c), m_rar) / comb_N_m if (N - int(c)) >= m_rar else 0.0) for c in counts)
        rar_k5 = exp_k / m_rar
    else:
        rar_k5 = K / N
    dkl = sum(pv * math.log((pv + eps) / (q_map.get(s, eps) + eps)) for s, pv in zip(subs, p))
    return pd.Series({'K_sub': K, 'Cmax': cmax, 'H_norm': H_norm, 'rar_K5': rar_k5, 'D_KL': dkl})

phylo_df = sub_counts.groupby(['GENE', 'MUTATION'], sort=False).apply(compute_phylo_row, include_groups=False).reset_index()
phylo_df = phylo_df.merge(minor_counts, on=['GENE', 'MUTATION'], how='left')
phylo_df['f_minor'] = phylo_df.apply(lambda r: (r['n_hetero_all'] + M_PRIOR * gene_rates_all.get(r['GENE'], glob_all)) / (r['N_v'] + M_PRIOR), axis=1)
phylo_df['f_minor_unmixed'] = phylo_df.apply(lambda r: (r['n_hetero_unmixed'] + M_PRIOR * gene_rates_unm.get(r['GENE'], glob_unm)) / (r['N_v_unmixed'] + M_PRIOR), axis=1)
phylo_df.to_parquet('/workspace/lineageguard/lineageguard_v/phylo_features.parquet', index=False)
print(f"Updated phylo_features.parquet: {len(phylo_df)} variants | global f_minor={glob_all:.4f}, unmixed={glob_unm:.4f}")

print("\n=== Updated reference variants (with MINOR_MUTATION + unmixed check) ===")
refs = [('ethA','S266R'), ('ethA','S390F'), ('rpoB','S450L'), ('katG','S315T'), ('embB','M306V'), ('gyrA','A90V'), ('gyrA','E21Q'), ('katG','R463L')]
rm = phylo_df.apply(lambda r: (r['GENE'], r['MUTATION']) in refs, axis=1)
print(phylo_df[rm][['GENE','MUTATION','N_v','Cmax','rar_K5','D_KL','n_hetero_all','n_hetero_unmixed','f_minor','f_minor_unmixed']].to_string(index=False))

# 2. Fetch H37Rv UniProt accessions & AlphaFold2 PDBs for TARGET_GENES
# Known H37Rv Rv locus tags for all 23 target genes
GENE_TO_RV = {
    'rpoB': 'Rv0667', 'katG': 'Rv1908c', 'inhA': 'Rv1484', 'fabG1': 'Rv1483',
    'embB': 'Rv3795', 'pncA': 'Rv2043c', 'ethA': 'Rv3854c', 'gyrA': 'Rv0006',
    'gyrB': 'Rv0005', 'gid': 'Rv3919c', 'rpsL': 'Rv0682', 'eis': 'Rv2416c',
    'tlyA': 'Rv1694', 'Rv0678': 'Rv0678', 'atpE': 'Rv1305', 'pepQ': 'Rv2535c',
    'ddn': 'Rv3547', 'fbiA': 'Rv3261', 'fbiB': 'Rv3262', 'fbiC': 'Rv1173',
    'rplC': 'Rv0701', 'fgd1': 'Rv0407', 'Rv2983': 'Rv2983'
}

print("\n=== Downloading H37Rv AlphaFold2 PDBs via UniProt + EBI AlphaFold API ===")
uniprot_map = {}
for gene, rv in GENE_TO_RV.items():
    pdb_path = f"/workspace/lineageguard/lineageguard_v/pdbs/{gene}.pdb"
    # Query UniProt for Mycobacterium tuberculosis H37Rv (taxon 83332)
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/search",
        params={"query": f"organism_id:83332 AND gene:{rv}", "format": "json", "size": 3},
        timeout=30
    )
    r.raise_for_status()
    results = r.json().get("results", [])
    if not results:
        print(f"  WARN: no UniProt hit for {gene} ({rv})")
        continue
    # Prefer reviewed (Swiss-Prot)
    results.sort(key=lambda x: 0 if "Swiss-Prot" in x.get("entryType", "") else 1)
    acc = results[0]["primaryAccession"]
    seq_len = results[0]["sequence"]["length"]
    # Query AlphaFold DB API
    af_r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=30)
    if af_r.status_code != 200 or not af_r.json():
        print(f"  WARN: no AlphaFold entry for {gene} ({rv} -> {acc})")
        continue
    pdb_url = af_r.json()[0]["pdbUrl"]
    if not os.path.exists(pdb_path):
        pr = requests.get(pdb_url, timeout=60)
        pr.raise_for_status()
        with open(pdb_path, "wb") as f:
            f.write(pr.content)
    uniprot_map[gene] = {"rv": rv, "uniprot": acc, "length": seq_len, "pdb": pdb_path}
    print(f"  OK {gene:7s} ({rv:7s}) -> {acc} (len={seq_len})")

with open("/workspace/lineageguard/lineageguard_v/uniprot_pdb_map.json", "w") as f:
    json.dump(uniprot_map, f, indent=2)
print(f"Downloaded {len(uniprot_map)}/{len(GENE_TO_RV)} AlphaFold2 PDBs.")
