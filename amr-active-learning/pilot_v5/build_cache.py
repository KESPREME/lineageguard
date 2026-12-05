import numpy as np, gzip, time, os, json
BASE="/workspace/lineageguard/al_redesign"
MEN=f"{BASE}/data/mendeley_ecoli"
CACHE=f"{BASE}/pilot_v5/cache"; os.makedirs(CACHE,exist_ok=True)
log=lambda m: print(f"[{time.strftime('%H:%M:%S')}] {m}",flush=True)

# ---- Pangenome P/A ----
log("Parsing pangenome Rtab...")
t0=time.time()
genes=[]; rows=[]; genome_ids=None
with gzip.open(f"{MEN}/gene_presence_absence.Rtab.gz","rt") as fh:
    header=fh.readline().rstrip("\n").split("\t")
    genome_ids=header[1:]
    n=len(genome_ids)
    for i,line in enumerate(fh):
        parts=line.rstrip("\n").split("\t")
        g=parts[0]
        v=np.frombuffer(("".join(parts[1:])).encode(),dtype=np.uint8)-48  # '0'/'1' -> 0/1
        if v.shape[0]!=n:  # fallback robust parse
            v=np.array([1 if x not in("0","") else 0 for x in parts[1:]],dtype=np.uint8)
        freq=v.mean()
        if 0.01<=freq<=0.99:   # keep variable accessory genes
            genes.append(g); rows.append(v.astype(np.uint8))
        if i%20000==0: log(f"  pangenome line {i} kept={len(genes)}")
PA=np.vstack(rows).T  # genomes x genes
log(f"Pangenome kept {PA.shape} in {time.time()-t0:.1f}s")
np.save(f"{CACHE}/pan_matrix.npy",PA)
json.dump({"genome_ids":genome_ids,"genes":genes},open(f"{CACHE}/pan_meta.json","w"))

# ---- Core-SNP ----
log("Parsing SNP VCF (streaming, keep top-variance sites)...")
t0=time.time()
snp_ids=None; sites=[]; site_names=[]; mafs=[]
with gzip.open(f"{MEN}/extend_E_coli.vcf.gz","rt") as fh:
    for line in fh:
        if line.startswith("##"): continue
        if line.startswith("#CHROM"):
            snp_ids=line.rstrip("\n").split("\t")[9:]; continue
        parts=line.rstrip("\n").split("\t")
        gts=parts[9:]
        v=np.frombuffer(("".join(gts)).encode(),dtype=np.uint8)-48
        if v.shape[0]!=len(snp_ids):
            v=np.array([ (1 if (x not in ("0","") ) else 0) for x in gts],dtype=np.uint8)
        else:
            v=(v>0).astype(np.uint8)  # any alt allele -> 1
        maf=v.mean()
        if 0.02<=maf<=0.98:
            sites.append(v); site_names.append(f"{parts[0]}:{parts[1]}"); mafs.append(min(maf,1-maf))
# keep top 20000 by MAF to bound memory
mafs=np.array(mafs)
order=np.argsort(-mafs)[:20000]
SNP=np.vstack([sites[i] for i in order]).T
site_names=[site_names[i] for i in order]
log(f"SNP kept {SNP.shape} (from {len(sites)} variable sites) in {time.time()-t0:.1f}s")
np.save(f"{CACHE}/snp_matrix.npy",SNP)
json.dump({"genome_ids":snp_ids,"sites":site_names},open(f"{CACHE}/snp_meta.json","w"))
log("CACHE_DONE")
