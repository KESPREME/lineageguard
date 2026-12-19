import os, json, time, requests
import numpy as np
import pandas as pd
import duckdb
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.Data.PDBData import protein_letters_3to1

os.makedirs('/workspace/lineageguard/lineageguard_v/pdbs', exist_ok=True)

GENE_TO_RV = {
    'rpoB': 'Rv0667', 'katG': 'Rv1908c', 'inhA': 'Rv1484', 'fabG1': 'Rv1483',
    'embB': 'Rv3795', 'pncA': 'Rv2043c', 'ethA': 'Rv3854c', 'gyrA': 'Rv0006',
    'gyrB': 'Rv0005', 'gid': 'Rv3919c', 'rpsL': 'Rv0682', 'eis': 'Rv2416c',
    'tlyA': 'Rv1694', 'Rv0678': 'Rv0678', 'atpE': 'Rv1305', 'pepQ': 'Rv2535c',
    'ddn': 'Rv3547', 'fbiA': 'Rv3261', 'fbiB': 'Rv3262', 'fbiC': 'Rv1173',
    'rplC': 'Rv0701', 'fgd1': 'Rv0407', 'Rv2983': 'Rv2983'
}

# Tien et al. 2013 theoretical max ASA (Angstrom^2) for RSA normalization
MAX_ASA = {
    'A':129.0,'R':274.0,'N':195.0,'D':193.0,'C':167.0,'E':223.0,'Q':225.0,'G':104.0,
    'H':224.0,'I':197.0,'L':201.0,'K':236.0,'M':224.0,'F':240.0,'P':159.0,'S':155.0,
    'T':172.0,'W':285.0,'Y':263.0,'V':174.0
}

def get_with_retry(url, params=None, tries=5, timeout=45):
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (attempt + 1))
                continue
            return r
        except Exception as e:
            if attempt == tries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed {url}")

uniprot_map = {}
map_path = "/workspace/lineageguard/lineageguard_v/uniprot_pdb_map.json"
if os.path.exists(map_path):
    with open(map_path) as f:
        uniprot_map = json.load(f)

for gene, rv in GENE_TO_RV.items():
    pdb_path = f"/workspace/lineageguard/lineageguard_v/pdbs/{gene}.pdb"
    if gene in uniprot_map and os.path.exists(pdb_path) and os.path.getsize(pdb_path) > 1000:
        continue
    r = get_with_retry(
        "https://rest.uniprot.org/uniprotkb/search",
        params={"query": f"organism_id:83332 AND gene:{rv}", "format": "json", "size": 5}
    )
    results = r.json().get("results", [])
    if not results:
        print(f"  WARN: no UniProt hit for {gene} ({rv})")
        continue
    results.sort(key=lambda x: 0 if "Swiss-Prot" in x.get("entryType", "") else 1)
    acc = results[0]["primaryAccession"]
    seq = results[0]["sequence"]["value"]
    af_r = get_with_retry(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    if af_r.status_code != 200 or not af_r.json():
        print(f"  WARN: no AlphaFold entry for {gene} ({rv} -> {acc})")
        continue
    pdb_url = af_r.json()[0]["pdbUrl"]
    pr = get_with_retry(pdb_url, timeout=60)
    with open(pdb_path, "wb") as f:
        f.write(pr.content)
    uniprot_map[gene] = {"rv": rv, "uniprot": acc, "length": len(seq), "sequence": seq, "pdb": pdb_path}
    print(f"  OK {gene:7s} ({rv:7s}) -> {acc} (len={len(seq)})")
    time.sleep(0.2)

with open(map_path, "w") as f:
    json.dump(uniprot_map, f, indent=2)
print(f"Total PDBs ready: {len(uniprot_map)}/{len(GENE_TO_RV)}")

# Extract per-residue 3D structural features (pLDDT, RSA, contact_8A, CA coords)
parser = PDBParser(QUIET=True)
sr = ShrakeRupley()
rows = []
for gene, info in sorted(uniprot_map.items()):
    struct = parser.get_structure(gene, info['pdb'])
    model = struct[0]
    sr.compute(model, level="R")
    chain = list(model.get_chains())[0]
    residues = [res for res in chain.get_residues() if res.id[0] == ' ']
    ca_coords = []
    res_meta = []
    for res in residues:
        pos = int(res.id[1])
        aa = protein_letters_3to1.get(res.get_resname().strip(), 'X')
        ca = res['CA'] if 'CA' in res else list(res.get_atoms())[0]
        plddt = float(ca.get_bfactor())
        sasa = float(res.sasa)
        rsa = min(1.5, sasa / MAX_ASA.get(aa, 200.0))
        ca_coords.append(ca.get_coord())
        res_meta.append((pos, aa, plddt, sasa, rsa))
    coords = np.array(ca_coords, dtype=np.float64)
    # Pairwise CA distances
    diff = coords[:, None, :] - coords[None, :, :]
    dist_mat = np.sqrt(np.sum(diff * diff, axis=-1))
    # 8 A contact density (excluding self)
    contact_8a = (dist_mat <= 8.0).sum(axis=1) - 1
    for idx, (pos, aa, plddt, sasa, rsa) in enumerate(res_meta):
        rows.append({
            'GENE': gene, 'POS': pos, 'WT_AA': aa,
            'pLDDT': plddt, 'SASA': sasa, 'RSA': rsa,
            'contact_8A': int(contact_8a[idx]),
            'CA_x': float(coords[idx, 0]), 'CA_y': float(coords[idx, 1]), 'CA_z': float(coords[idx, 2])
        })

struct_df = pd.DataFrame(rows)
struct_df.to_parquet('/workspace/lineageguard/lineageguard_v/pdb_features.parquet', index=False)
print(f"Saved pdb_features.parquet: {len(struct_df)} residues across {struct_df['GENE'].nunique()} proteins")

# Verify alignment against WHO v2 R/S missense variants in EFFECTS.parquet
con = duckdb.connect()
v2 = con.execute("""
    SELECT DISTINCT GENE, MUTATION, PREDICTION
    FROM '/workspace/lineageguard/data_g/EFFECTS.parquet'
    WHERE PREDICTION IN ('R', 'S') AND GENE != 'mmpL5'
      AND regexp_matches(MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(MUTATION, 1, 1) != substr(MUTATION, length(MUTATION), 1)
""").df()
struct_lookup = dict(zip(zip(struct_df['GENE'], struct_df['POS']), struct_df['WT_AA']))
matched, mismatched, missing = 0, [], []
for _, r in v2.iterrows():
    g, mut = r['GENE'], r['MUTATION']
    wt, pos = mut[0], int(mut[1:-1])
    if (g, pos) not in struct_lookup:
        missing.append((g, mut))
    elif struct_lookup[(g, pos)] == wt:
        matched += 1
    else:
        mismatched.append((g, mut, struct_lookup[(g, pos)]))
print(f"WHO v2 residue alignment check: matched={matched}/{len(v2)}, mismatched={len(mismatched)}, missing={len(missing)}")
if mismatched:
    print("  Mismatched samples:", mismatched[:10])
if missing:
    print("  Missing samples:", missing[:10])
