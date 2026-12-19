import re
import math
import duckdb
import numpy as np
import pandas as pd
import openpyxl

AA3TO1 = {
    'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G',
    'His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S',
    'Thr':'T','Trp':'W','Tyr':'Y','Val':'V'
}

ESSENTIAL_GENES = {'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1'}
LOF_GENES = {'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'}
TARGET_GENES = sorted(ESSENTIAL_GENES | LOF_GENES)

con = duckdb.connect()
con.execute("SET threads TO 8;")
con.execute("SET memory_limit = '10GB';")

# 1. Check FRS / IS_MINOR behavior specifically on missense rows in TARGET_GENES
print("=== 1. MUTATIONS.parquet IS_MINOR / FRS behavior on TARGET_GENES missense ===")
genes_sql = ",".join(f"'{g}'" for g in TARGET_GENES)
df_frs = con.execute(f"""
    SELECT
        IS_MINOR,
        COUNT(*) AS n_rows,
        SUM(CASE WHEN FRS IS NOT NULL THEN 1 ELSE 0 END) AS n_frs_nonnull,
        MIN(FRS) AS min_frs,
        QUANTILE_CONT(FRS, 0.5) AS med_frs,
        MAX(FRS) AS max_frs,
        SUM(CASE WHEN FRS >= 0.10 AND FRS < 0.75 THEN 1 ELSE 0 END) AS n_hetero_10_75,
        SUM(CASE WHEN MINOR_READS > 0 THEN 1 ELSE 0 END) AS n_minor_reads_pos
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet'
    WHERE GENE IN ({genes_sql})
      AND regexp_matches(MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(MUTATION, 1, 1) != substr(MUTATION, length(MUTATION), 1)
    GROUP BY IS_MINOR
""").df()
print(df_frs.to_string())

# 2. Compute label-free phylogeny/homoplasy + f_minor features across ALL TARGET_GENES missense variants
print("\n=== 2. Computing label-free phylogeny & f_minor features (54,057 genomes, zero phenotype labels) ===")
# Global sublineage prior q_s across all 54,057 genomes
q_df = con.execute("""
    SELECT SUBLINEAGE, COUNT(*) AS n_sub
    FROM '/workspace/lineageguard/.firecrawl/GENOMES.parquet'
    WHERE SUBLINEAGE IS NOT NULL
    GROUP BY SUBLINEAGE
""").df()
total_genomes = int(q_df['n_sub'].sum())
q_map = dict(zip(q_df['SUBLINEAGE'], q_df['n_sub'] / total_genomes))
print(f"Total genomes with sublineage: {total_genomes}, distinct sublineages: {len(q_map)}")

# Aggregate (GENE, MUTATION, SUBLINEAGE) counts + heteroresistance counts strictly from unlabeled MUTATIONS + GENOMES
sub_counts = con.execute(f"""
    SELECT
        m.GENE,
        m.MUTATION,
        g.SUBLINEAGE,
        COUNT(DISTINCT m.UNIQUEID) AS n_v_s
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND regexp_matches(m.MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(m.MUTATION, 1, 1) != substr(m.MUTATION, length(m.MUTATION), 1)
    GROUP BY m.GENE, m.MUTATION, g.SUBLINEAGE
""").df()

minor_counts = con.execute(f"""
    SELECT
        m.GENE,
        m.MUTATION,
        COUNT(DISTINCT m.UNIQUEID) AS N_v,
        COUNT(DISTINCT CASE WHEN m.FRS >= 0.10 AND m.FRS < 0.75 THEN m.UNIQUEID END) AS n_hetero_frs,
        COUNT(DISTINCT CASE WHEN m.IS_MINOR THEN m.UNIQUEID END) AS n_is_minor_genomes
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND regexp_matches(m.MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(m.MUTATION, 1, 1) != substr(m.MUTATION, length(m.MUTATION), 1)
    GROUP BY m.GENE, m.MUTATION
""").df()

print(f"Unique (GENE, MUTATION) missense variants in CRyPTIC TARGET_GENES: {len(minor_counts)}")

# Compute gene-level empirical Bayes priors for f_minor (mean rate per gene with pseudo-count strength M=5)
M_PRIOR = 5.0
gene_rates = minor_counts.groupby('GENE').apply(
    lambda d: d['n_hetero_frs'].sum() / max(d['N_v'].sum(), 1), include_groups=False
).to_dict()
global_rate = minor_counts['n_hetero_frs'].sum() / max(minor_counts['N_v'].sum(), 1)
print(f"Global heteroresistance rate (0.10<=FRS<0.75) across TARGET_GENES missense: {global_rate:.4f}")

# Compute scale-invariant phylogenetic stats per (GENE, MUTATION)
eps = 1e-6
m_rar = 5

def compute_phylo_row(grp):
    counts = grp['n_v_s'].to_numpy(dtype=np.int64)
    subs = grp['SUBLINEAGE'].to_numpy()
    N = int(counts.sum())
    K = len(counts)
    p = counts / N
    cmax = float(p.max())
    # Normalized Shannon entropy across observed sublineages (log2(N) or log(min(N, S))? Use log(S) or log(m) — let's compute H_raw / log(len(q_map)) and also H / log(N) if N>1)
    H = float(-np.sum(p * np.log(p + 1e-15)))
    H_norm = H / math.log(min(N, len(q_map))) if N > 1 else 0.0
    # Rarefied richness E[K_v | m=5]
    if N >= m_rar:
        comb_N_m = math.comb(N, m_rar)
        exp_k = 0.0
        for c in counts:
            rem = N - int(c)
            p_miss = math.comb(rem, m_rar) / comb_N_m if rem >= m_rar else 0.0
            exp_k += (1.0 - p_miss)
        rar_k5 = exp_k / m_rar  # scaled to (0, 1] for comparability with K/N when N<5
        rar_k5_raw = exp_k
    else:
        rar_k5 = K / N
        rar_k5_raw = K * (m_rar / N) if N > 0 else 0.0
    # Background-corrected KL divergence D_KL(p_v || q)
    dkl = 0.0
    for s, pv in zip(subs, p):
        qs = q_map.get(s, eps)
        dkl += pv * math.log((pv + eps) / (qs + eps))
    return pd.Series({
        'K_sub': K,
        'Cmax': cmax,
        'H_norm': H_norm,
        'rar_K5': rar_k5,
        'rar_K5_raw': rar_k5_raw,
        'D_KL': dkl
    })

phylo_df = sub_counts.groupby(['GENE', 'MUTATION'], sort=False).apply(compute_phylo_row, include_groups=False).reset_index()
phylo_df = phylo_df.merge(minor_counts, on=['GENE', 'MUTATION'], how='left')
phylo_df['f_minor_raw'] = phylo_df['n_hetero_frs'] / phylo_df['N_v']
phylo_df['f_minor'] = phylo_df.apply(
    lambda r: (r['n_hetero_frs'] + M_PRIOR * gene_rates.get(r['GENE'], global_rate)) / (r['N_v'] + M_PRIOR),
    axis=1
)
phylo_df['f_is_minor_eb'] = phylo_df.apply(
    lambda r: (r['n_is_minor_genomes'] + M_PRIOR * global_rate) / (r['N_v'] + M_PRIOR),
    axis=1
)
phylo_df.to_parquet('/workspace/lineageguard/lineageguard_v/phylo_features.parquet', index=False)
print("Saved phylo_features.parquet:", len(phylo_df), "rows")

# 3. Inspect ethA S266R specifically
print("\n=== 3. ethA S266R label-free profile ===")
print(phylo_df[(phylo_df['GENE']=='ethA') & (phylo_df['MUTATION']=='S266R')].to_string(index=False))
print("Top sublineages for ethA S266R:")
print(sub_counts[(sub_counts['GENE']=='ethA') & (sub_counts['MUTATION']=='S266R')].sort_values('n_v_s', ascending=False).head(5).to_string(index=False))

# Compare with known canonical resistance mutations (rpoB S450L, katG S315T, embB M306V, ethA S390F, gyrA A90V)
print("\n=== Reference canonical R variants (label-free profile) ===")
refs = [('rpoB','S450L'), ('katG','S315T'), ('embB','M306V'), ('gyrA','A90V'), ('ethA','S390F'), ('katG','R463L'), ('gyrA','E21Q')]
ref_mask = phylo_df.apply(lambda r: (r['GENE'], r['MUTATION']) in refs, axis=1)
print(phylo_df[ref_mask][['GENE','MUTATION','N_v','K_sub','Cmax','rar_K5_raw','H_norm','D_KL','f_minor_raw','f_minor']].to_string(index=False))

# 4. BLIND WHO v3 unlabeled CRyPTIC genome-count audit (NEVER READ GRADING/R/S COLUMNS!)
print("\n=== 4. BLIND WHO v3 code=4 & code=5 missense CRyPTIC unlabeled count audit ===")
wb = openpyxl.load_workbook('/workspace/lineageguard/panel_sources/B09961-eng.xlsx', read_only=True, data_only=True)
ws = wb['Simplified_Graded_Mutation_List']
rows_iter = ws.iter_rows(values_only=True)
hdr = list(next(rows_iter))
assert hdr[0] == 'drug' and hdr[1] == 'variant' and hdr[14] == 'SUPPORTING DATASET' and 'Changes' in str(hdr[18])

pat = re.compile(r'^([A-Za-z0-9_]+)_p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$')
nv_map = dict(zip(zip(phylo_df['GENE'], phylo_df['MUTATION']), phylo_df['N_v']))
# Also check all genes in MUTATIONS.parquet for any WHO v3 variant outside TARGET_GENES
all_nv_df = con.execute("""
    SELECT GENE, MUTATION, COUNT(DISTINCT UNIQUEID) AS N_v
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet'
    WHERE regexp_matches(MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(MUTATION, 1, 1) != substr(MUTATION, length(MUTATION), 1)
    GROUP BY GENE, MUTATION
""").df()
all_nv_map = dict(zip(zip(all_nv_df['GENE'], all_nv_df['MUTATION']), all_nv_df['N_v']))

for target_code in [4, 5]:
    # ONLY read columns 0 (drug), 1 (variant), 14 (supporting dataset), 18 (code) — STRICT BLINDING!
    recs = []
    wb2 = openpyxl.load_workbook('/workspace/lineageguard/panel_sources/B09961-eng.xlsx', read_only=True, data_only=True)
    ws2 = wb2['Simplified_Graded_Mutation_List']
    it = ws2.iter_rows(values_only=True)
    next(it)
    for row in it:
        code = row[18]
        if code != target_code:
            continue
        drug = row[0]
        var = str(row[1]) if row[1] else ''
        ds = str(row[14]) if row[14] else ''
        m = pat.match(var)
        if not m:
            continue
        gene, a1, pos, a2 = m.groups()
        if a1 not in AA3TO1 or a2 not in AA3TO1 or a1 == a2:
            continue
        mut1 = f"{AA3TO1[a1]}{pos}{AA3TO1[a2]}"
        nv = int(all_nv_map.get((gene, mut1), 0))
        recs.append({'drug': drug, 'gene': gene, 'mut': mut1, 'ds': ds, 'N_v': nv, 'in_target_genes': gene in TARGET_GENES})
    wb2.close()
    rdf = pd.DataFrame(recs)
    print(f"\n--- WHO v3 code={target_code} missense rows (BLIND — ZERO R/S LABELS READ) ---")
    print(f"Total drug-variant missense rows: {len(rdf)}, unique (gene, mut): {rdf[['gene','mut']].drop_duplicates().shape[0]}")
    if len(rdf) > 0:
        bins = pd.cut(rdf['N_v'], bins=[-1, 0, 3, 10, 1000000], labels=['0 (absent)', '1-3 (low)', '4-10 (med)', '>10 (high)'])
        print("CRyPTIC N_v distribution (all rows):")
        print(bins.value_counts().sort_index().to_string())
        print("In TARGET_GENES:", rdf['in_target_genes'].value_counts().to_dict())
        if not rdf['in_target_genes'].all():
            print("Genes NOT in TARGET_GENES:", rdf[~rdf['in_target_genes']]['gene'].value_counts().to_dict())
        print("SUPPORTING DATASET breakdown:")
        print(rdf['ds'].value_counts().to_string())
        print("Top drugs (blind counts):")
        print(rdf['drug'].value_counts().head(12).to_string())
wb.close()
