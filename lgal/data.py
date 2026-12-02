"""Data loading for the Yu, Wheeler & Barquist (2025) release (PLAN_v5.1 section C3).

Species: ecoli (local v5 cache), kp, sa (v5.1 caches built from Mendeley zs2mbjv7dn v3).
Only genomes with BOTH a binary label (R/S; I dropped) and cached pangenome+SNP features are used.
v5.1 fix: only Yu `split` values matching `clade_<k>` are clades. `training` / `val` rows are kept
out of L0, pseudo-targets and gates, and reported in an audit table (audit_table()).
"""
import os, re, json, numpy as np, pandas as pd

BASE = "/workspace/lineageguard/al_redesign"
SPECIES = {
    "ecoli": dict(cache=f"{BASE}/pilot_v5/cache", split=f"{BASE}/data/AMR_prediction/clade_split/extend_E_coli",
                  anno=f"{BASE}/data/mendeley_ecoli/gene_presence_absence_name_to_anno.tsv",
                  organism="Escherichia"),
    "kp": dict(cache=f"{BASE}/pilot_v51/cache_kp", split=f"{BASE}/data/mendeley_kp",
               anno=f"{BASE}/data/mendeley_kp/gene_presence_absence_name_to_anno.tsv",
               organism="Klebsiella_pneumoniae"),
    "sa": dict(cache=f"{BASE}/pilot_v51/cache_sa", split=f"{BASE}/data/mendeley_sa",
               anno=f"{BASE}/data/mendeley_sa/gene_presence_absence_name_to_anno.tsv",
               organism="Staphylococcus_aureus"),
}
CLADE_RE = re.compile(r"^clade_\d+$")
_cache = {}

def _load_cache(species):
    if species not in _cache:
        c = SPECIES[species]["cache"]
        _cache[species] = (np.load(f"{c}/pan_matrix.npy"), json.load(open(f"{c}/pan_meta.json")),
                           np.load(f"{c}/snp_matrix.npy"), json.load(open(f"{c}/snp_meta.json")))
    return _cache[species]

def list_drugs(species="ecoli"):
    d = SPECIES[species]["split"]
    return sorted(f[len("train_test_split_"):-4] for f in os.listdir(d)
                  if f.startswith("train_test_split_") and f.endswith(".tsv"))

list_ecoli_drugs = lambda: list_drugs("ecoli")

class PairData:
    """One organism-drug pair restricted to clade_* genomes with features and a label."""
    def __init__(self, drug, species="ecoli"):
        pan, pmeta, snp, smeta = _load_cache(species)
        self.drug = drug; self.species = species
        df = pd.read_csv(f"{SPECIES[species]['split']}/train_test_split_{drug}.tsv", sep="\t",
                         dtype=str).dropna(subset=["genome_id"])
        df = df[df["genome_id"].str.match(r"^[0-9A-Za-z].*")]
        self.raw_counts = df.groupby(["split", "SIR"]).size().unstack(fill_value=0).to_dict("index")
        df = df[df["SIR"].isin(["R", "S"])].copy()
        df["y"] = (df["SIR"] == "R").astype(int)
        pan_index = {g: i for i, g in enumerate(pmeta["genome_ids"])}
        snp_index = {g: i for i, g in enumerate(smeta["genome_ids"])}
        keep = df["genome_id"].map(lambda g: g in pan_index and g in snp_index)
        self.n_dropped_nofeat = int((~keep).sum())
        df = df[keep]
        is_clade = df["split"].map(lambda s: bool(CLADE_RE.match(s)))
        self.audit_df = df[~is_clade].reset_index(drop=True)      # training / val etc.
        df = df[is_clade].reset_index(drop=True)
        self.df = df
        self.genome_ids = df["genome_id"].tolist()
        self.clades = df["split"].tolist()
        self.y = df["y"].to_numpy()
        self.pan = pan[[pan_index[g] for g in self.genome_ids]]
        self.snp = snp[[snp_index[g] for g in self.genome_ids]]
        self.pan_genes = pmeta["genes"]; self.snp_sites = smeta["sites"]

    def audit_table(self):
        out = {}
        for s, g in self.audit_df.groupby("split"):
            out[s] = dict(n=int(len(g)), R=int(g["y"].sum()), S=int((g["y"] == 0).sum()))
        return out

    def clade_counts(self):
        out = {}
        for c in sorted(set(self.clades)):
            yy = self.y[self.mask([c])]
            out[c] = dict(n=int(len(yy)), R=int(yy.sum()), S=int((yy == 0).sum()))
        return out

    def verify_clades(self, max_n=400, seed=0):
        """PLAN_v5.1 C3: clade verified if median within-clade Hamming < median distance to other
        clade_* genomes (subsampled to max_n per clade for memory)."""
        rng = np.random.default_rng(seed); res = {}
        cl = sorted(set(self.clades)); sub = {}
        for c in cl:
            idx = np.where(self.mask([c]))[0]
            sub[c] = rng.choice(idx, min(max_n, len(idx)), replace=False)
        X = self.snp.astype(np.float32)
        for c in cl:
            A = X[sub[c]]
            others = np.concatenate([sub[o] for o in cl if o != c]) if len(cl) > 1 else np.array([], int)
            from scipy.spatial.distance import pdist, cdist
            w = float(np.median(pdist(A, "hamming"))) if len(A) > 1 else np.nan
            b = float(np.median(cdist(A, X[others], "hamming"))) if len(others) else np.nan
            res[c] = dict(within_median=w, between_median=b, verified=bool(np.isfinite(b) and w < b))
        return res

    def clade_list(self, min_r=40, min_s=40, min_n=215, verified=None):
        """Eligible pseudo-target clades (PLAN_v5.1 C3): >=40 R, >=40 S, n>=215 (N_pool>=150)."""
        out = []
        for c, d in self.clade_counts().items():
            if verified is not None and not verified.get(c, {}).get("verified", False):
                continue
            if d["R"] >= min_r and d["S"] >= min_s and d["n"] >= min_n:
                out.append(c)
        return out

    def mask(self, clades):
        s = set(clades)
        return np.array([cc in s for cc in self.clades])


def attach_amr(pair, pack, drug):
    """Align a species-level AMR pack (§3–§4) onto this pair's genomes. No new labels."""
    idx = {g: i for i, g in enumerate(pack["genome_ids"])}
    n = len(pair.genome_ids)
    nf = len(pack["names"])
    X = np.zeros((n, nf), dtype=np.uint8)
    valid = np.zeros(n, dtype=bool)
    K = np.empty(n, dtype=object)
    q = np.full(n, np.nan)
    c = np.zeros(n, dtype=np.int16)
    for j, g in enumerate(pair.genome_ids):
        i = idx.get(g)
        if i is None or not pack["valid"][i]:
            continue
        valid[j] = True
        X[j] = pack["X"][i]
        K[j] = pack["K"][drug][i]
        q[j] = pack["q"][drug][i]
        c[j] = pack["c"][drug][i]
    pair.amr = X
    pair.amr_names = list(pack["names"])
    pair.amr_valid = valid
    pair.catK = K
    pair.catq = q
    pair.catc = c
    return pair
