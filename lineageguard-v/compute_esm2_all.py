import os, sys, json, time, math
import numpy as np
import pandas as pd
import duckdb
import torch
import torch.nn.functional as F
from transformers import AutoTokenizer, AutoModelForMaskedLM
from concurrent.futures import ProcessPoolExecutor, as_completed

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}
MODEL_NAME = "facebook/esm2_t30_150M_UR50D"
CACHE_DIR = "/workspace/lineageguard/lineageguard_v/esm2_cache"
os.makedirs(CACHE_DIR, exist_ok=True)

with open("/workspace/lineageguard/lineageguard_v/uniprot_pdb_map.json") as f:
    UMAP = json.load(f)
with open("/workspace/lineageguard/lineageguard_v/gene_offsets.json") as f:
    OFFSETS = json.load(f)

def get_window(seq, pos1, max_len=1000):
    L = len(seq)
    if L <= max_len:
        return seq, pos1 - 1
    half = max_len // 2
    start = max(0, min(L - max_len, (pos1 - 1) - half))
    return seq[start:start+max_len], (pos1 - 1) - start

_TOK = None
_MODEL = None
_AA_IDS = None

def _init_worker(n_threads):
    global _TOK, _MODEL, _AA_IDS
    torch.set_num_threads(n_threads)
    _TOK = AutoTokenizer.from_pretrained(MODEL_NAME)
    _MODEL = AutoModelForMaskedLM.from_pretrained(MODEL_NAME)
    _MODEL.eval()
    _AA_IDS = [_TOK.convert_tokens_to_ids(a) for a in AA20]

def score_gene_positions(args):
    gene, positions_needed = args
    seq = UMAP[gene]['sequence']
    L = len(seq)
    cache_path = os.path.join(CACHE_DIR, f"{gene}.npz")
    cached = {}
    if os.path.exists(cache_path):
        d = np.load(cache_path)
        for p, lp in zip(d['positions'].tolist(), d['logp']):
            cached[int(p)] = lp

    # Always ensure the 40 saturation positions are present
    n_sat = min(L, 40)
    sat_positions = sorted(set(int(x) for x in np.linspace(1, L, n_sat)))
    all_req = sorted(set(positions_needed) | set(sat_positions))
    missing = [p for p in all_req if p not in cached]

    t0 = time.time()
    if missing:
        bs = 8 if L > 600 else 16
        win_groups = {}
        for pos1 in missing:
            subseq, loc0 = get_window(seq, pos1, max_len=1000)
            win_groups.setdefault(subseq, []).append((pos1, loc0))
        with torch.no_grad():
            for subseq, items in win_groups.items():
                inp = _TOK(subseq, return_tensors="pt")['input_ids']
                for i in range(0, len(items), bs):
                    chunk = items[i:i+bs]
                    B = len(chunk)
                    ids = inp.repeat(B, 1)
                    for b, (pos1, loc0) in enumerate(chunk):
                        ids[b, loc0 + 1] = _TOK.mask_token_id
                    logits = _MODEL(input_ids=ids).logits
                    for b, (pos1, loc0) in enumerate(chunk):
                        aa_logits = logits[b, loc0 + 1, _AA_IDS]
                        logp = F.log_softmax(aa_logits, dim=-1).numpy().astype(np.float32)
                        cached[pos1] = logp

        pos_arr = np.array(sorted(cached.keys()), dtype=np.int32)
        lp_arr = np.stack([cached[int(p)] for p in pos_arr], axis=0)
        np.savez_compressed(cache_path, positions=pos_arr, logp=lp_arr)

    return gene, L, len(missing), len(cached), time.time() - t0

def extract_features_table(df_pairs):
    # Load caches for all genes in df_pairs
    gene_caches = {}
    gene_sat_stats = {}
    for g in sorted(df_pairs['GENE'].unique()):
        seq = UMAP[g]['sequence']
        L = len(seq)
        d = np.load(os.path.join(CACHE_DIR, f"{g}.npz"))
        cmap = {int(p): lp.astype(np.float64) for p, lp in zip(d['positions'].tolist(), d['logp'])}
        gene_caches[g] = cmap
        n_sat = min(L, 40)
        sat_positions = sorted(set(int(x) for x in np.linspace(1, L, n_sat)))
        sat_llrs = []
        for p in sat_positions:
            wt_aa = seq[p - 1]
            if wt_aa not in AA_TO_IDX:
                continue
            lp = cmap[p]
            wt_lp = lp[AA_TO_IDX[wt_aa]]
            for a_idx in range(20):
                if a_idx != AA_TO_IDX[wt_aa]:
                    sat_llrs.append(float(lp[a_idx] - wt_lp))
        gene_sat_stats[g] = (float(np.mean(sat_llrs)), float(np.std(sat_llrs) + 1e-8))

    rows = []
    for _, r in df_pairs.iterrows():
        g = r['GENE']
        mut = r['MUTATION']
        pos_pdb = int(r['POS_PDB'])
        seq = UMAP[g]['sequence']
        L = len(seq)
        wt_aa = seq[pos_pdb - 1]
        mut_aa = mut[-1]
        cmap = gene_caches[g]
        lp = cmap[pos_pdb]
        wt_lp = float(lp[AA_TO_IDX[wt_aa]])
        mut_lp = float(lp[AA_TO_IDX[mut_aa]])
        llr = mut_lp - wt_lp
        mu, sd = gene_sat_stats[g]
        z_esm = (llr - mu) / sd
        probs = np.exp(lp)
        H_site = float(-np.sum(probs * lp))
        local_Hs = []
        for dp in (-2, -1, 0, 1, 2):
            p2 = pos_pdb + dp
            if 1 <= p2 <= L and p2 in cmap:
                lp2 = cmap[p2]
                local_Hs.append(float(-np.sum(np.exp(lp2) * lp2)))
        H_local5 = float(np.mean(local_Hs))
        rows.append({
            'GENE': g, 'MUTATION': mut, 'POS_PDB': pos_pdb,
            'esm_llr': llr, 'esm_z': z_esm, 'esm_H': H_site,
            'esm_logp_wt': wt_lp, 'esm_H_local5': H_local5
        })
    return pd.DataFrame(rows)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "v3"
    n_workers = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    n_threads = max(1, 8 // n_workers)

    if mode == "v3":
        v3 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v3_blind_meta.parquet')
        pairs = v3[['GENE', 'MUTATION', 'WT', 'POS_H37RV', 'MUT']].drop_duplicates().copy()
        out_path = '/workspace/lineageguard/lineageguard_v/who_v3_esm2_feats.parquet'
    elif mode == "eval1b":
        con = duckdb.connect()
        pairs = con.execute("""
            WITH u_iso AS (
                SELECT DISTINCT p.UNIQUEID, p.DRUG
                FROM '/workspace/lineageguard/data_g/PREDICTIONS.parquet' p
                JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g ON p.UNIQUEID = g.UNIQUEID
                WHERE p.DRUG IN ('ETH','EMB','DLM','CFZ','BDQ','LEV','MXF')
                  AND p.PREDICTION = 'U'
                  AND g.LINEAGE IN ('lineage2', 'lineage3', 'lineage4')
            )
            SELECT DISTINCT e.GENE, e.MUTATION
            FROM '/workspace/lineageguard/data_g/EFFECTS.parquet' e
            JOIN u_iso u ON e.UNIQUEID = u.UNIQUEID AND e.DRUG = u.DRUG
            WHERE e.PREDICTION = 'U'
              AND e.GENE != 'mmpL5'
              AND regexp_matches(e.MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
              AND substr(e.MUTATION, 1, 1) != substr(e.MUTATION, length(e.MUTATION), 1)
            ORDER BY e.GENE, e.MUTATION
        """).df()
        pairs['WT'] = pairs['MUTATION'].str[0]
        pairs['POS_H37RV'] = pairs['MUTATION'].str[1:-1].astype(int)
        pairs['MUT'] = pairs['MUTATION'].str[-1]
        out_path = '/workspace/lineageguard/lineageguard_v/eval1b_u_vars_esm2_feats.parquet'
    else:
        raise ValueError(f"Unknown mode: {mode}")

    pairs['POS_PDB'] = pairs.apply(lambda r: int(r['POS_H37RV']) + OFFSETS.get(r['GENE'], 0), axis=1)

    # Verify 100% WT match
    for _, r in pairs.iterrows():
        seq = UMAP[r['GENE']]['sequence']
        p = int(r['POS_PDB'])
        assert 1 <= p <= len(seq) and seq[p-1] == r['WT'], f"WT mismatch: {r['GENE']} {r['MUTATION']} pdb={p}"
    print(f"[{mode}] 100% WT alignment verified on {len(pairs)} unique (GENE, MUTATION) pairs across {pairs['GENE'].nunique()} genes.", flush=True)

    pos_by_gene = {}
    for _, r in pairs.iterrows():
        g = r['GENE']
        L = len(UMAP[g]['sequence'])
        p = int(r['POS_PDB'])
        s = pos_by_gene.setdefault(g, set())
        for dp in (-2, -1, 0, 1, 2):
            if 1 <= p + dp <= L:
                s.add(p + dp)

    # Sort longest genes first for optimal parallel load balancing
    tasks = sorted([(g, sorted(ps)) for g, ps in pos_by_gene.items()],
                   key=lambda x: len(x[1]) * len(UMAP[x[0]]['sequence']), reverse=True)
    print(f"[{mode}] Running {len(tasks)} genes with {n_workers} workers x {n_threads} threads...", flush=True)

    t_start = time.time()
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(n_threads,)) as ex:
        futs = [ex.submit(score_gene_positions, t) for t in tasks]
        done = 0
        for fut in as_completed(futs):
            g, L, n_new, n_tot, dt = fut.result()
            done += 1
            print(f"  [{done:2d}/{len(tasks)}] {g:10s} (L={L:4d}): newly_scored={n_new:4d}, cached={n_tot:4d}, {dt:5.1f}s", flush=True)

    print(f"[{mode}] All genes finished in {time.time()-t_start:.1f}s. Extracting features...", flush=True)
    feats = extract_features_table(pairs)
    feats.to_parquet(out_path, index=False)
    print(f"[{mode}] Saved {len(feats)} rows to {out_path}", flush=True)

    # Sanity check against WHO v2 overlapping pairs if any
    v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
    m = feats.merge(v2[['GENE', 'MUTATION', 'esm_llr', 'esm_z', 'esm_H', 'esm_H_local5']], on=['GENE', 'MUTATION'], suffixes=('_new', '_v2'))
    if len(m) > 0:
        max_diff = max(
            (m['esm_llr_new'] - m['esm_llr_v2']).abs().max(),
            (m['esm_z_new'] - m['esm_z_v2']).abs().max(),
            (m['esm_H_new'] - m['esm_H_v2']).abs().max(),
            (m['esm_H_local5_new'] - m['esm_H_local5_v2']).abs().max(),
        )
        print(f"[{mode}] Sanity check vs who_v2_with_esm2 ({len(m)} overlapping pairs): max_abs_diff = {max_diff:.2e}", flush=True)

if __name__ == '__main__':
    main()
