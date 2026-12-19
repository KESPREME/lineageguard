import os, json, time, math
import numpy as np
import pandas as pd
import duckdb
import torch
import torch.nn.functional as F
from transformers import AutoTokenizer, AutoModelForMaskedLM

torch.set_num_threads(8)

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
ESSENTIAL_GENES = {'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1'}
LOF_GENES = {'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'}
GENE_OFFSETS = {'rpoB': 6}  # UniProt P9WGY9 is +6 vs H37Rv NC_000962.3

with open("/workspace/lineageguard/lineageguard_v/uniprot_pdb_map.json") as f:
    umap = json.load(f)

# 1. Build clean WHO v2 graded missense dataset from EFFECTS.parquet
con = duckdb.connect()
raw_v2 = con.execute("""
    SELECT DISTINCT GENE, MUTATION, PREDICTION, EVIDENCE
    FROM '/workspace/lineageguard/data_g/EFFECTS.parquet'
    WHERE PREDICTION IN ('R', 'S') AND GENE != 'mmpL5'
      AND regexp_matches(MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(MUTATION, 1, 1) != substr(MUTATION, length(MUTATION), 1)
""").df()

# Filter out Silent mutation start-codon artifacts (e.g., ethA c.3G>C, Rv0678 c.1G>T, pepQ c.1G>A)
silent_mask = raw_v2['EVIDENCE'].fillna('').str.contains('Silent mutation', case=False)
print(f"Raw WHO v2 non-mmpL5 non-synonymous rows: {len(raw_v2)} | Silent-rule artifacts removed: {silent_mask.sum()}")
if silent_mask.any():
    print(raw_v2[silent_mask][['GENE', 'MUTATION', 'PREDICTION']].to_string(index=False))

clean = raw_v2[~silent_mask].copy()
# Deduplicate to unique (GENE, MUTATION) — check if any conflicts remain
grp = clean.groupby(['GENE', 'MUTATION'])['PREDICTION'].nunique()
conflicts = grp[grp > 1]
print(f"Remaining R/S conflicts after removing silent-rule artifacts: {len(conflicts)}")

v2 = clean.drop_duplicates(subset=['GENE', 'MUTATION']).copy()
v2['y'] = (v2['PREDICTION'] == 'R').astype(int)
v2['WT'] = v2['MUTATION'].str[0]
v2['MUT'] = v2['MUTATION'].str[-1]
v2['POS_H37RV'] = v2['MUTATION'].str[1:-1].astype(int)
v2['POS_PDB'] = v2.apply(lambda r: r['POS_H37RV'] + GENE_OFFSETS.get(r['GENE'], 0), axis=1)
v2['is_essential'] = v2['GENE'].isin(ESSENTIAL_GENES).astype(int)
v2['is_G1'] = v2['EVIDENCE'].fillna('').str.contains('1\\) Assoc w R', regex=True).astype(int)

# Verify every variant matches PDB/UniProt WT (except bacterial GTG/TTG start codons at pos 1)
mism = []
for _, r in v2.iterrows():
    seq = umap[r['GENE']]['sequence']
    p = r['POS_PDB']
    if p < 1 or p > len(seq) or seq[p-1] != r['WT']:
        mism.append((r['GENE'], r['MUTATION'], p, seq[p-1] if 1 <= p <= len(seq) else 'OOB'))
print(f"Clean WHO v2 unique missense: N={len(v2)} (R={v2['y'].sum()}, S={(v2['y']==0).sum()}) | WT mismatches={len(mism)}")
if mism:
    print("  Mismatches (start codons):", mism)

v2.to_parquet('/workspace/lineageguard/lineageguard_v/who_v2_missense.parquet', index=False)

# 2. Load ESM-2 150M
t0 = time.time()
model_name = "facebook/esm2_t30_150M_UR50D"
tok = AutoTokenizer.from_pretrained(model_name)
model = AutoModelForMaskedLM.from_pretrained(model_name)
model.eval()
aa_token_ids = [tok.convert_tokens_to_ids(a) for a in AA20]
aa_to_idx = {a: i for i, a in enumerate(AA20)}
print(f"ESM-2 150M loaded in {time.time()-t0:.1f}s")

def get_window(seq, pos1, max_len=1000):
    """Return (subseq, local_idx0) centered on 1-based pos1, respecting max_len."""
    L = len(seq)
    if L <= max_len:
        return seq, pos1 - 1
    half = max_len // 2
    start = max(0, min(L - max_len, (pos1 - 1) - half))
    return seq[start:start+max_len], (pos1 - 1) - start

def run_masked_positions(seq, positions_1based, batch_size=16):
    """Compute exact masked-marginal log-probs over AA20 for a list of 1-based positions."""
    results = {}
    # Group by identical window to batch efficiently
    win_groups = {}
    for pos1 in positions_1based:
        subseq, loc0 = get_window(seq, pos1, max_len=1000)
        win_groups.setdefault(subseq, []).append((pos1, loc0))
    with torch.no_grad():
        for subseq, items in win_groups.items():
            inp = tok(subseq, return_tensors="pt")['input_ids']  # (1, L+2)
            for i in range(0, len(items), batch_size):
                chunk = items[i:i+batch_size]
                B = len(chunk)
                ids = inp.repeat(B, 1)
                for b, (pos1, loc0) in enumerate(chunk):
                    ids[b, loc0 + 1] = tok.mask_token_id
                logits = model(input_ids=ids).logits  # (B, L+2, V)
                for b, (pos1, loc0) in enumerate(chunk):
                    aa_logits = logits[b, loc0 + 1, aa_token_ids]
                    logp = F.log_softmax(aa_logits, dim=-1).numpy()
                    results[pos1] = logp
    return results

# Compute exact masked-marginal for:
# (a) All WHO v2 variant positions + their +/-2 neighbors
# (b) 40 evenly-spaced saturation positions per gene (for within-protein masked-marginal mean/std)
v2_genes = sorted(v2['GENE'].unique())
# Also include ethA S266R position (266 +/- 2)
pos_by_gene = {g: set() for g in v2_genes}
for _, r in v2.iterrows():
    g, p = r['GENE'], int(r['POS_PDB'])
    L = len(umap[g]['sequence'])
    for dp in (-2, -1, 0, 1, 2):
        if 1 <= p + dp <= L:
            pos_by_gene[g].add(p + dp)
if 'ethA' in pos_by_gene:
    for dp in (-2, -1, 0, 1, 2):
        pos_by_gene['ethA'].add(266 + dp)

sat_pos_by_gene = {}
for g in v2_genes:
    L = len(umap[g]['sequence'])
    n_sat = min(L, 40)
    sat_positions = sorted(set(int(x) for x in np.linspace(1, L, n_sat)))
    sat_pos_by_gene[g] = sat_positions
    pos_by_gene[g].update(sat_positions)

total_pos = sum(len(s) for s in pos_by_gene.values())
print(f"Running exact masked-marginal ESM-2 150M on {total_pos} positions across {len(v2_genes)} genes...")

pos_logp = {}  # (gene, pos1) -> np.array(20,)
gene_sat_stats = {}  # gene -> (mu, sd) of masked-marginal 19*n_sat LLRs

t1 = time.time()
for g in v2_genes:
    seq = umap[g]['sequence']
    positions = sorted(pos_by_gene[g])
    tg = time.time()
    bs = 8 if len(seq) > 600 else 16
    res_map = run_masked_positions(seq, positions, batch_size=bs)
    for p, lp in res_map.items():
        pos_logp[(g, p)] = lp
    # Saturation distribution across the evenly-spaced positions
    sat_llrs = []
    for p in sat_pos_by_gene[g]:
        wt_aa = seq[p - 1]
        if wt_aa not in aa_to_idx:
            continue
        lp = res_map[p]
        wt_lp = lp[aa_to_idx[wt_aa]]
        for a_idx in range(20):
            if a_idx != aa_to_idx[wt_aa]:
                sat_llrs.append(float(lp[a_idx] - wt_lp))
    gene_sat_stats[g] = (float(np.mean(sat_llrs)), float(np.std(sat_llrs) + 1e-8))
    print(f"  {g:7s} (L={len(seq):4d}, n_pos={len(positions):3d}): {time.time()-tg:.1f}s | sat mu={gene_sat_stats[g][0]:.3f}, sd={gene_sat_stats[g][1]:.3f}", flush=True)

print(f"Finished all masked-marginal ESM-2 scoring in {time.time()-t1:.1f}s")

# Extract features for all WHO v2 variants + ethA S266R
def extract_esm_feats(gene, mut, pos_pdb):
    seq = umap[gene]['sequence']
    wt_aa = seq[pos_pdb - 1]  # use PDB/UniProt WT (handles GTG/TTG start codons)
    mut_aa = mut[-1]
    lp = pos_logp[(gene, pos_pdb)]
    wt_lp = float(lp[aa_to_idx[wt_aa]])
    mut_lp = float(lp[aa_to_idx[mut_aa]])
    llr = mut_lp - wt_lp
    mu, sd = gene_sat_stats[gene]
    z_esm = (llr - mu) / sd
    probs = np.exp(lp)
    H_site = float(-np.sum(probs * lp))
    # Local 5-residue entropy
    L = len(seq)
    local_Hs = []
    for dp in (-2, -1, 0, 1, 2):
        p2 = pos_pdb + dp
        if 1 <= p2 <= L and (gene, p2) in pos_logp:
            lp2 = pos_logp[(gene, p2)]
            local_Hs.append(float(-np.sum(np.exp(lp2) * lp2)))
    H_local5 = float(np.mean(local_Hs))
    return pd.Series({
        'esm_llr': llr, 'esm_z': z_esm, 'esm_H': H_site,
        'esm_logp_wt': wt_lp, 'esm_H_local5': H_local5
    })

esm_feats = v2.apply(lambda r: extract_esm_feats(r['GENE'], r['MUTATION'], int(r['POS_PDB'])), axis=1)
v2_out = pd.concat([v2.reset_index(drop=True), esm_feats.reset_index(drop=True)], axis=1)
v2_out.to_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet', index=False)

# Also save ethA S266R ESM-2 features
etha_266 = extract_esm_feats('ethA', 'S266R', 266)
print("\n=== ethA S266R ESM-2 150M features ===")
print(etha_266.to_string())

print("\n=== Quick WHO v2 ESM-2 separation check (mean R vs mean S) ===")
print(v2_out.groupby(['is_essential', 'y'])[['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt']].mean().to_string())
