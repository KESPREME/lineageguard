"""Data loading for the Yu, Wheeler & Barquist (2025) release (E. coli local cache).

Only genomes that have BOTH a phenotype label and cached pangenome+SNP features
are used. I (intermediate) phenotypes are dropped for the binary task (logged).
"""
import os, json, numpy as np, pandas as pd

BASE = "/workspace/lineageguard/al_redesign"
CACHE = f"{BASE}/pilot_v5/cache"
SPLIT = f"{BASE}/data/AMR_prediction/clade_split/extend_E_coli"

_pan = None; _pan_meta = None; _snp = None; _snp_meta = None

def _load_cache():
    global _pan, _pan_meta, _snp, _snp_meta
    if _pan is None:
        _pan = np.load(f"{CACHE}/pan_matrix.npy")
        _pan_meta = json.load(open(f"{CACHE}/pan_meta.json"))
        _snp = np.load(f"{CACHE}/snp_matrix.npy")
        _snp_meta = json.load(open(f"{CACHE}/snp_meta.json"))
    return _pan, _pan_meta, _snp, _snp_meta

def list_ecoli_drugs():
    out = []
    for f in sorted(os.listdir(SPLIT)):
        if f.startswith("train_test_split_") and f.endswith(".tsv"):
            out.append(f[len("train_test_split_"):-4])
    return out

class PairData:
    """One organism-drug pair restricted to genomes with features and a label."""
    def __init__(self, drug):
        pan, pmeta, snp, smeta = _load_cache()
        self.drug = drug
        df = pd.read_csv(f"{SPLIT}/train_test_split_{drug}.tsv", sep="\t",
                         dtype=str).dropna(subset=["genome_id"])
        df = df[df["genome_id"].str.match(r"^[0-9A-Za-z].*")]
        # binarize
        df = df[df["SIR"].isin(["R", "S"])].copy()
        df["y"] = (df["SIR"] == "R").astype(int)
        pan_index = {g: i for i, g in enumerate(pmeta["genome_ids"])}
        snp_index = {g: i for i, g in enumerate(smeta["genome_ids"])}
        keep = df["genome_id"].map(lambda g: g in pan_index and g in snp_index)
        self.n_dropped_nofeat = int((~keep).sum())
        df = df[keep].reset_index(drop=True)
        self.df = df
        self.genome_ids = df["genome_id"].tolist()
        self.clades = df["split"].tolist()
        self.y = df["y"].to_numpy()
        pi = [pan_index[g] for g in self.genome_ids]
        si = [snp_index[g] for g in self.genome_ids]
        self.pan = pan[pi]           # genomes x pan_genes (uint8)
        self.snp = snp[si]           # genomes x snp_sites (uint8)
        self.pan_genes = pmeta["genes"]
        self.snp_sites = smeta["sites"]

    def clade_list(self, min_r=40, min_s=40, min_n=150):
        """Source clades eligible as pseudo-targets: >=40 R, >=40 S, N>=150."""
        out = []
        for c in sorted(set(self.clades)):
            idx = [i for i, cc in enumerate(self.clades) if cc == c]
            yy = self.y[idx]
            if (yy == 1).sum() >= min_r and (yy == 0).sum() >= min_s and len(idx) >= min_n:
                out.append(c)
        return out

    def mask(self, clades):
        return np.array([cc in set(clades) for cc in self.clades])
