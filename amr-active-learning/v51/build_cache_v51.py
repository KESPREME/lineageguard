"""Build uint8 pangenome + core-SNP caches for one Yu species (same rules as pilot_v5/build_cache.py:
accessory genes with 0.01<=freq<=0.99; SNP sites any-alt->1 with 0.02<=MAF<=0.98, top 20,000 by MAF).
Two-pass VCF read to bound memory."""
import numpy as np, gzip, time, os, json, sys, glob, heapq
sp = sys.argv[1]  # kp | sa
BASE = "/workspace/lineageguard/al_redesign"
MEN = f"{BASE}/data/mendeley_{sp}"; CACHE = f"{BASE}/pilot_v51/cache_{sp}"; os.makedirs(CACHE, exist_ok=True)
log = lambda m: print(f"[{time.strftime('%H:%M:%S')}] {sp} {m}", flush=True)
def parse(parts, n):
    v = np.frombuffer("".join(parts).encode(), dtype=np.uint8) - 48
    if v.shape[0] != n:
        v = np.array([0 if x in ("0", "", ".") else 1 for x in parts], dtype=np.uint8)
    return (v > 0).astype(np.uint8)
genes = []; rows = []
with gzip.open(f"{MEN}/gene_presence_absence.Rtab.gz", "rt") as fh:
    gids = fh.readline().rstrip("\n").split("\t")[1:]; n = len(gids); ntot = 0
    for line in fh:
        p = line.rstrip("\n").split("\t"); ntot += 1
        v = parse(p[1:], n); f = v.mean()
        if 0.01 <= f <= 0.99: genes.append(p[0]); rows.append(v)
PA = np.vstack(rows).T; np.save(f"{CACHE}/pan_matrix.npy", PA)
json.dump({"genome_ids": gids, "genes": genes, "n_genes_total": ntot}, open(f"{CACHE}/pan_meta.json", "w"))
log(f"pangenome {PA.shape} kept of {ntot} genes"); del PA, rows
vcf = glob.glob(f"{MEN}/*.vcf.gz")[0]
heap = []; nvar = 0; nsites = 0
with gzip.open(vcf, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#CHROM"): sids = line.rstrip("\n").split("\t")[9:]
            continue
        p = line.rstrip("\n").split("\t"); nsites += 1
        v = parse(p[9:], len(sids)); m = v.mean()
        if 0.02 <= m <= 0.98:
            nvar += 1; key = (min(m, 1 - m), nsites)
            if len(heap) < 20000: heapq.heappush(heap, key)
            elif key > heap[0]: heapq.heapreplace(heap, key)
keep = set(k[1] for k in heap); log(f"vcf pass1: {nsites} sites, {nvar} variable, keep {len(keep)}")
cols = []; names = []; i = 0
with gzip.open(vcf, "rt") as fh:
    for line in fh:
        if line[0] == "#": continue
        i += 1
        if i in keep:
            p = line.rstrip("\n").split("\t"); cols.append(parse(p[9:], len(sids))); names.append(f"{p[0]}:{p[1]}")
SNP = np.vstack(cols).T; np.save(f"{CACHE}/snp_matrix.npy", SNP)
json.dump({"genome_ids": sids, "sites": names, "n_sites_total": nsites, "n_variable": nvar}, open(f"{CACHE}/snp_meta.json", "w"))
log(f"SNP {SNP.shape}"); log("CACHE_DONE")
