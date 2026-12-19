import os, re, json, math, time, requests
import numpy as np
import pandas as pd
import duckdb
from concurrent.futures import ThreadPoolExecutor
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.Data.PDBData import protein_letters_3to1

os.makedirs('/workspace/lineageguard/lineageguard_v/pdbs', exist_ok=True)

# 1. Load Mycobrowser table + 48 gene list
myco = pd.read_csv('/workspace/lineageguard/lineageguard_v/mycobrowser_H37Rv.txt', sep='\t', low_memory=False)
with open('/workspace/lineageguard/lineageguard_v/blocker1_audit.json') as f:
    b1 = json.load(f)

ESSENTIAL_CORE = {'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1'}
LOF_CORE = {'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'}
CORE_23 = sorted(ESSENTIAL_CORE | LOF_CORE)
ALL_48 = sorted(set(CORE_23) | set(b1['all_emerging']))

gene_meta = {}
for g in ALL_48:
    m = myco[(myco['Name'] == g) | (myco['Locus'] == g)]
    assert len(m) == 1, f"Expected 1 match for {g}, got {len(m)}"
    row = m.iloc[0]
    gene_meta[g] = {'locus': str(row['Locus']), 'uniprot': str(row['UniProt_AC']).strip()}

# 2. Fetch exact DeJesus et al. 2017 call from Mycobrowser gene pages for all 48 genes
def fetch_dejesus(item):
    g, info = item
    url = f"https://mycobrowser.epfl.ch/genes/{info['locus']}"
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=20)
            if r.status_code == 200:
                txt = re.sub(r'<[^>]+>', ' ', r.text)
                txt = re.sub(r'\s+', ' ', txt)
                # Find sentence mentioning DeJesus et al. 2017
                m = re.search(r'([^.]{0,180}DeJesus et al\.?\s*2017[^.]*\.)', txt, re.I)
                snippet = m.group(1).strip() if m else "NOT_FOUND"
                low = snippet.lower()
                if 'essential domain' in low:
                    call, is_ess = 'ESD', 1
                elif 'non-essential' in low or 'nonessential' in low:
                    call, is_ess = 'NE', 0
                elif 'growth defect' in low:
                    call, is_ess = 'GD', 0
                elif 'growth advantage' in low:
                    call, is_ess = 'GA', 0
                elif 'essential gene' in low:
                    call, is_ess = 'ES', 1
                else:
                    call, is_ess = 'UNKNOWN', -1
                return g, call, is_ess, snippet
        except Exception:
            time.sleep(1.0)
    return g, 'ERR', -1, ''

with ThreadPoolExecutor(max_workers=8) as ex:
    dej_res = list(ex.map(fetch_dejesus, sorted(gene_meta.items())))

dejesus_map = {}
print("=== LOCK 4A: DeJesus et al. 2017 ESSENTIALITY CALLS (ALL 48 GENES) ===")
core_mismatches = []
for g, call, is_ess, snip in sorted(dej_res):
    dejesus_map[g] = {'locus': gene_meta[g]['locus'], 'uniprot': gene_meta[g]['uniprot'], 'dejesus_call': call, 'is_essential': is_ess, 'snippet': snip}
    tag = "CORE" if g in CORE_23 else "EMERG"
    if g in CORE_23:
        prev = 1 if g in ESSENTIAL_CORE else 0
        if prev != is_ess:
            core_mismatches.append((g, prev, call, is_ess, snip))
    print(f"  [{tag:5s}] {g:8s} ({gene_meta[g]['locus']:7s}) -> {call:7s} (is_essential={is_ess}) | {snip[:85]}")

print(f"\nCore-23 vs DeJesus-2017 discrepancies: {len(core_mismatches)}")
for cm in core_mismatches:
    print("  DIFF:", cm)

with open('/workspace/lineageguard/lineageguard_v/dejesus_48_genes.json', 'w') as f:
    json.dump(dejesus_map, f, indent=2)

# 3. Download missing AlphaFold2 PDBs for all 25 emerging genes
map_path = "/workspace/lineageguard/lineageguard_v/uniprot_pdb_map.json"
with open(map_path) as f:
    uniprot_map = json.load(f)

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
        except Exception:
            if attempt == tries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed {url}")

print("\n=== LOCK 4B: DOWNLOADING ALPHAFOLD2 PDBs FOR 25 EMERGING GENES ===")
for g in ALL_48:
    pdb_path = f"/workspace/lineageguard/lineageguard_v/pdbs/{g}.pdb"
    if g in uniprot_map and os.path.exists(pdb_path) and os.path.getsize(pdb_path) > 1000 and 'sequence' in uniprot_map[g]:
        continue
    acc = gene_meta[g]['uniprot']
    rv = gene_meta[g]['locus']
    # Fetch sequence from UniProt
    ur = get_with_retry(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    seq = ur.json()['sequence']['value']
    af_r = get_with_retry(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    if af_r.status_code != 200 or not af_r.json():
        print(f"  WARN: no AlphaFold entry for {g} ({rv} -> {acc})")
        continue
    pdb_url = af_r.json()[0]["pdbUrl"]
    pr = get_with_retry(pdb_url, timeout=60)
    with open(pdb_path, "wb") as f:
        f.write(pr.content)
    uniprot_map[g] = {"rv": rv, "uniprot": acc, "length": len(seq), "sequence": seq, "pdb": pdb_path}
    print(f"  OK {g:8s} ({rv:7s}) -> {acc} (len={len(seq)})")
    time.sleep(0.15)

with open(map_path, "w") as f:
    json.dump(uniprot_map, f, indent=2)
print(f"Total PDBs ready: {len(uniprot_map)}/{len(ALL_48)}")

# 4. Extract 3D structural features for all 48 proteins
MAX_ASA = {
    'A':129.0,'R':274.0,'N':195.0,'D':193.0,'C':167.0,'E':223.0,'Q':225.0,'G':104.0,
    'H':224.0,'I':197.0,'L':201.0,'K':236.0,'M':224.0,'F':240.0,'P':159.0,'S':155.0,
    'T':172.0,'W':285.0,'Y':263.0,'V':174.0
}
parser = PDBParser(QUIET=True)
sr = ShrakeRupley()
rows = []
for g in ALL_48:
    if g not in uniprot_map:
        continue
    info = uniprot_map[g]
    struct = parser.get_structure(g, info['pdb'])
    model = struct[0]
    sr.compute(model, level="R")
    chain = list(model.get_chains())[0]
    residues = [res for res in chain.get_residues() if res.id[0] == ' ']
    ca_coords, res_meta = [], []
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
    diff = coords[:, None, :] - coords[None, :, :]
    dist_mat = np.sqrt(np.sum(diff * diff, axis=-1))
    contact_8a = (dist_mat <= 8.0).sum(axis=1) - 1
    for idx, (pos, aa, plddt, sasa, rsa) in enumerate(res_meta):
        rows.append({
            'GENE': g, 'POS': pos, 'WT_AA': aa,
            'pLDDT': plddt, 'SASA': sasa, 'RSA': rsa,
            'contact_8A': int(contact_8a[idx]),
            'CA_x': float(coords[idx, 0]), 'CA_y': float(coords[idx, 1]), 'CA_z': float(coords[idx, 2])
        })
struct_df = pd.DataFrame(rows)
struct_df.to_parquet('/workspace/lineageguard/lineageguard_v/pdb_features_all48.parquet', index=False)
print(f"Saved pdb_features_all48.parquet: {len(struct_df)} residues across {struct_df['GENE'].nunique()} proteins")

# 5. Automated WT-residue alignment check on WHO v3 blind variants (detect any offsets!)
v3_meta = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v3_blind_meta.parquet')
v3_uniq = v3_meta[['GENE', 'MUTATION', 'WT', 'POS_H37RV', 'MUT']].drop_duplicates().copy()
struct_lookup = dict(zip(zip(struct_df['GENE'], struct_df['POS']), struct_df['WT_AA']))

print("\n=== LOCK 4C: AUTOMATED WT-RESIDUE ALIGNMENT CHECK ON WHO v3 (BLIND TO R/S) ===")
detected_offsets = {'rpoB': 6}
for g, grp in v3_uniq.groupby('GENE'):
    # Test offset=0 first, then try -50..+50 if any mismatches
    off0_match = sum(struct_lookup.get((g, int(r['POS_H37RV'])), None) == r['WT'] for _, r in grp.iterrows())
    if off0_match == len(grp):
        if g in detected_offsets:
            pass
    else:
        best_off, best_m = 0, off0_match
        for off in range(-50, 51):
            m = sum(struct_lookup.get((g, int(r['POS_H37RV']) + off), None) == r['WT'] for _, r in grp.iterrows())
            if m > best_m:
                best_m, best_off = m, off
        detected_offsets[g] = best_off
        print(f"  OFFSET DETECTED: {g:8s} | offset=0 matched {off0_match}/{len(grp)} -> best offset={best_off:+d} matches {best_m}/{len(grp)}")
        if best_m < len(grp):
            for _, r in grp.iterrows():
                got = struct_lookup.get((g, int(r['POS_H37RV']) + best_off), 'OOB')
                if got != r['WT']:
                    print(f"    MISMATCH: {g} {r['MUTATION']} (pos_pdb={int(r['POS_H37RV'])+best_off}, pdb_wt={got})")

# Final verification across ALL WHO v3 unique variants with detected_offsets
total_ok, total_bad = 0, []
for _, r in v3_uniq.iterrows():
    g = r['GENE']
    p_pdb = int(r['POS_H37RV']) + detected_offsets.get(g, 0)
    got = struct_lookup.get((g, p_pdb), 'OOB')
    if got == r['WT']:
        total_ok += 1
    else:
        total_bad.append((g, r['MUTATION'], p_pdb, got))
print(f"WHO v3 WT-residue alignment summary: {total_ok}/{len(v3_uniq)} matched | mismatches={len(total_bad)}")
if total_bad:
    print("  Remaining mismatches:", total_bad)
print("Final GENE_OFFSETS:", detected_offsets)
with open('/workspace/lineageguard/lineageguard_v/gene_offsets.json', 'w') as f:
    json.dump(detected_offsets, f, indent=2)
