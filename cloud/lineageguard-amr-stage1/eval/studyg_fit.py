"""Study G leave-one-lineage-out fit.

Label: post-hoc-informed internal validation after Study F.
No causal or clinical claim. Sealed files are not read.
"""

from __future__ import annotations

import hashlib

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

from eval.studyf import truncation_weight
from features.blosum62 import blosum62
from features.matrix import passes_allele_frequency

SEED = 20261114
SPEC_MIN = 0.859
SPEND = 0.015
RUNG_ORDER = ("B1", "B2", "B3", "B5", "B6")
RUNG_COLUMNS = {
    "B1": ["lof", "upstream"],
    "B2": ["lof", "upstream", "rare_nonsyn"],
    "B3": ["lof", "upstream", "rare_nonsyn", "blosum"],
    "B5": ["lof", "upstream", "rare_nonsyn", "blosum", "dosage"],
    "B6": ["lof", "upstream", "rare_nonsyn", "blosum", "dosage", "min_rsa", "min_dist", "inh_fab"],
    "B6+": ["lof", "upstream", "rare_nonsyn", "blosum", "dosage", "min_rsa", "min_dist", "inh_fab", "ethr", "msha"],
    "B2_syn": ["syn"],
}
FEATURE_NAMES = ["lof", "upstream", "rare_nonsyn", "blosum", "dosage", "min_rsa", "min_dist", "inh_fab", "ethr", "msha", "syn", "syn_all"]
WEBB6 = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
GENE_CODE = {"ethA": 0, "inhA": 1, "fabG1": 2, "ethR": 3, "mshA": 4}


class FitFailed(RuntimeError):
    pass


def mcclish_pauc(y: np.ndarray, score: np.ndarray, spec_min: float = SPEC_MIN) -> float:
    """McClish partial AUC on specificity [spec_min, 1], scaled to [0.5, 1] at the extremes."""
    y = np.asarray(y).astype(int)
    score = np.asarray(score, dtype=float)
    if y.size == 0 or len(np.unique(y)) < 2:
        return float("nan")
    fpr, tpr, _ = roc_curve(y, score)
    limit = 1.0 - spec_min
    if limit <= 0:
        return float("nan")
    point = float(np.interp(limit, fpr, tpr))
    keep = fpr < limit
    xs = np.concatenate([fpr[keep], [limit]])
    ys = np.concatenate([tpr[keep], [point]])
    raw = float(np.trapezoid(ys, xs))
    floor = 0.5 * limit * limit
    span = limit - floor
    if span <= 0:
        return float("nan")
    return 0.5 * (1.0 + (raw - floor) / span)


def stratified_metric(y, score, lineage, fn) -> float:
    y = np.asarray(y).astype(int)
    score = np.asarray(score, dtype=float)
    lineage = np.asarray(lineage)
    num = 0.0
    den = 0.0
    for level in sorted(set(lineage.tolist())):
        mask = lineage == level
        part_y = y[mask]
        resistant = int(part_y.sum())
        susceptible = int(part_y.size - resistant)
        if resistant == 0 or susceptible == 0:
            continue
        value = fn(part_y, score[mask])
        if value != value:
            continue
        weight = resistant * susceptible
        num += weight * float(value)
        den += weight
    if den == 0:
        return float("nan")
    return num / den


def stratified_pauc(y, score, lineage) -> float:
    return stratified_metric(y, score, lineage, mcclish_pauc)


def stratified_auroc(y, score, lineage) -> float:
    def _auc(part_y, part_score):
        return float(roc_auc_score(part_y, part_score))

    return stratified_metric(y, score, lineage, _auc)


def stratified_auprc(y, score, lineage) -> float:
    """R-weighted mean of per-lineage average precision."""
    y = np.asarray(y).astype(int)
    score = np.asarray(score, dtype=float)
    lineage = np.asarray(lineage)
    num = 0.0
    den = 0.0
    for level in sorted(set(lineage.tolist())):
        mask = lineage == level
        part = y[mask]
        resistant = int(part.sum())
        if resistant == 0 or resistant == part.size:
            continue
        num += resistant * float(average_precision_score(part, score[mask]))
        den += resistant
    if den == 0:
        return float("nan")
    return num / den


def tie_uniforms(ids: np.ndarray, seed: int = SEED) -> np.ndarray:
    out = np.empty(len(ids), dtype=float)
    for index, identifier in enumerate(ids):
        digest = hashlib.sha256(f"{seed}:{identifier}".encode()).digest()
        out[index] = int.from_bytes(digest[:8], "little") / float(2**64)
    return out


def operating_point(scores: np.ndarray, q: float) -> tuple[float, float]:
    """Threshold and tie fraction whose expected flag rate on `scores` is q."""
    scores = np.asarray(scores, dtype=float)
    n = int(scores.size)
    need = float(q) * n
    if n == 0 or need <= 0:
        return float("inf"), 0.0
    if need >= n:
        return float("-inf"), 1.0
    ordered = np.sort(scores)[::-1]
    index = min(n - 1, max(0, int(np.ceil(need)) - 1))
    tau = float(ordered[index])
    above = int(np.sum(scores > tau + 1e-12))
    ties = int(np.sum(np.abs(scores - tau) <= 1e-12))
    fraction = 0.0 if ties == 0 else float(np.clip((need - above) / ties, 0.0, 1.0))
    return tau, fraction


def flag_scores(scores: np.ndarray, tau: float, fraction: float, uniforms: np.ndarray) -> np.ndarray:
    scores = np.asarray(scores, dtype=float)
    tied = np.abs(scores - tau) <= 1e-12
    return (scores > tau + 1e-12) | (tied & (uniforms < fraction))


def expected_flags(scores: np.ndarray, tau: float, fraction: float) -> float:
    scores = np.asarray(scores, dtype=float)
    above = float(np.sum(scores > tau + 1e-12))
    ties = float(np.sum(np.abs(scores - tau) <= 1e-12))
    return above + fraction * ties


class MutationTable:
    def __init__(self, frame: pd.DataFrame, n_isolates: int):
        self.n = n_isolates
        self.isolate = frame["isolate"].to_numpy(dtype=int)
        self.variant = frame["variant"].to_numpy(dtype=int)
        self.gene = frame["gene"].to_numpy(dtype=int)
        self.lof = frame["lof"].to_numpy(dtype=bool)
        self.upstream = frame["upstream"].to_numpy(dtype=bool)
        self.nonsyn = frame["nonsyn"].to_numpy(dtype=bool)
        self.missense = frame["missense"].to_numpy(dtype=bool)
        self.syn = frame["syn"].to_numpy(dtype=bool)
        self.weight = frame["weight"].to_numpy(dtype=float)
        self.blosum = frame["blosum"].to_numpy(dtype=float)
        self.dosage = frame["dosage"].to_numpy(dtype=float)
        self.rsa = frame["rsa"].to_numpy(dtype=float)
        self.dist = frame["dist"].to_numpy(dtype=float)
        self.n_var = int(self.variant.max()) + 1 if len(self.variant) else 0
        self.names = frame.attrs.get("names", [])

    def features(
        self,
        weights: np.ndarray,
        lineage: np.ndarray,
        sublineage: np.ndarray,
        allowed: np.ndarray | None = None,
    ) -> dict[str, np.ndarray]:
        n = self.n
        counts = np.bincount(self.variant, weights=weights[self.isolate], minlength=self.n_var).astype(float)
        clade = np.zeros(self.n_var, dtype=bool)
        groups = []
        for level in sorted(set(lineage.tolist())):
            groups.append(lineage == level)
        for level in sorted(set(sublineage.tolist())):
            if level:
                groups.append(sublineage == level)
        for group in groups:
            inside_w = np.where(group, weights, 0.0)
            outside_w = np.where(group, 0.0, weights)
            inside_n = float(inside_w.sum())
            outside_n = float(outside_w.sum())
            if inside_n < 20 or outside_n <= 0:
                continue
            inside = np.bincount(self.variant, weights=inside_w[self.isolate], minlength=self.n_var)
            outside = np.bincount(self.variant, weights=outside_w[self.isolate], minlength=self.n_var)
            clade |= (inside / inside_n >= 0.90) & (outside / outside_n <= 0.10) & (inside > 0)
        rare = (counts < 5) & ~clade
        if allowed is not None:
            rare = rare & allowed
            clade = clade | ~allowed
        keep = ~clade[self.variant]
        out = {name: np.zeros(n, dtype=float) for name in FEATURE_NAMES}
        lof_rows = self.lof & keep
        np.add.at(out["lof"], self.isolate[lof_rows], self.weight[lof_rows])
        up_rows = self.upstream & keep
        out["upstream"][self.isolate[up_rows]] = 1.0
        rare_rows = rare[self.variant]
        nonsyn = self.nonsyn & rare_rows & (self.gene == 0)
        np.add.at(out["rare_nonsyn"], self.isolate[nonsyn], 1.0)
        miss = self.missense & rare_rows & (self.gene == 0)
        np.add.at(out["blosum"], self.isolate[miss], self.blosum[miss])
        np.add.at(out["dosage"], self.isolate[miss], self.dosage[miss])
        rsa_rows = nonsyn & np.isfinite(self.rsa)
        if bool(rsa_rows.any()):
            rsa = np.full(n, np.inf)
            dist = np.full(n, np.inf)
            np.minimum.at(rsa, self.isolate[rsa_rows], self.rsa[rsa_rows])
            np.minimum.at(dist, self.isolate[rsa_rows], self.dist[rsa_rows])
            present = np.isfinite(rsa)
            out["min_rsa"][present] = rsa[present]
            out["min_dist"][present] = dist[present]
        other = self.nonsyn & rare_rows & np.isin(self.gene, [1, 2])
        np.add.at(out["inh_fab"], self.isolate[other], 1.0)
        ethr = self.nonsyn & rare_rows & (self.gene == 3)
        msha = self.nonsyn & rare_rows & (self.gene == 4)
        np.add.at(out["ethr"], self.isolate[ethr], 1.0)
        np.add.at(out["msha"], self.isolate[msha], 1.0)
        syn = self.syn & rare_rows & (self.gene == 0)
        syn_all = self.syn & rare_rows
        np.add.at(out["syn"], self.isolate[syn], 1.0)
        np.add.at(out["syn_all"], self.isolate[syn_all], 1.0)
        out["rare_mask"] = rare
        out["counts"] = counts
        return out


def matrix_from(features: dict[str, np.ndarray], columns: list[str]) -> np.ndarray:
    return np.column_stack([features[name] for name in columns])


def fit_scores(x: np.ndarray, y: np.ndarray, train: np.ndarray) -> np.ndarray:
    if train.size < 2 or len(np.unique(y[train])) < 2:
        raise FitFailed("source rule-negatives do not have both classes")
    train_x = x[train]
    center = train_x.mean(axis=0)
    scale = train_x.std(axis=0)
    scale[scale < 1e-8] = 1.0
    scaled = (x - center) / scale
    model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=400)
    model.fit(scaled[train], y[train])
    return model.decision_function(scaled)


def build_mutation_frame(routed: pd.DataFrame, cohort: pd.DataFrame, structure: pd.DataFrame) -> MutationTable:
    index = {sample: i for i, sample in enumerate(cohort["UNIQUEID"].astype(str))}
    rows = []
    names: dict[str, int] = {}
    for record in routed.itertuples(index=False):
        isolate = index.get(str(record.UNIQUEID))
        if isolate is None or record.is_null or record.is_minor:
            continue
        if not passes_allele_frequency(
            float(record.frs) if record.frs == record.frs else float("nan"),
            False,
            False,
            0.75,
        ):
            continue
        gene = GENE_CODE.get(str(record.GENE))
        if gene is None:
            continue
        kind = str(record.kind)
        codon = None if record.codon != record.codon or record.codon is None else int(record.codon)
        lof = kind in {"nonsense", "frameshift", "start_loss", "gene_deletion"} and gene == 0
        upstream = kind == "upstream_indel" and gene == 0
        nonsyn = kind in {"missense", "inframe_indel"}
        missense = kind == "missense"
        syn = kind == "synonymous"
        if not (lof or upstream or nonsyn or syn):
            continue
        variant_name = f"{record.GENE}:{record.base}"
        variant = names.setdefault(variant_name, len(names))
        weight = 0.0
        if lof:
            weight = truncation_weight(codon, 489, start_loss=kind == "start_loss" or codon is None)
        score = 0.0
        if missense and len(str(record.base)) >= 2:
            amino = blosum62(str(record.base)[0], str(record.base)[-1])
            score = 0.0 if amino is None else float(amino)
        dosage = 1.0 if record.frs != record.frs else float(record.frs)
        rsa = float("nan")
        dist = float("nan")
        if nonsyn and gene == 0 and codon is not None and int(codon) in structure.index:
            rsa = float(structure.loc[int(codon), "rsa"])
            dist = float(structure.loc[int(codon), "ca_distance_to_binding_site_A"])
        rows.append((isolate, variant, gene, lof, upstream, nonsyn, missense, syn, weight, score, dosage, rsa, dist))
    frame = pd.DataFrame(
        rows,
        columns=["isolate", "variant", "gene", "lof", "upstream", "nonsyn", "missense", "syn", "weight", "blosum", "dosage", "rsa", "dist"],
    )
    if frame.empty:
        frame = pd.DataFrame(columns=["isolate", "variant", "gene", "lof", "upstream", "nonsyn", "missense", "syn", "weight", "blosum", "dosage", "rsa", "dist"])
        frame["variant"] = frame["variant"].astype(int)
    names_list = [""] * len(names)
    for name, number in names.items():
        names_list[number] = name
    frame.attrs["names"] = names_list
    return MutationTable(frame, len(cohort))


def resample_indices(groups: dict[str, np.ndarray], levels: list[str], rng: np.random.Generator) -> tuple[np.ndarray, dict[str, int]]:
    pieces = []
    distinct = {}
    for level in levels:
        sites = groups[level]
        keys = list(sites)
        if not keys:
            distinct[level] = 0
            continue
        drawn = rng.choice(len(keys), size=len(keys), replace=True)
        distinct[level] = int(len(set(drawn.tolist())))
        for index in drawn:
            pieces.append(sites[keys[int(index)]])
    if not pieces:
        return np.array([], dtype=int), distinct
    return np.concatenate(pieces), distinct


def site_groups(lineage: np.ndarray, site: np.ndarray) -> dict[str, dict[str, np.ndarray]]:
    grouped: dict[str, dict[str, list[int]]] = {}
    for index, (level, place) in enumerate(zip(lineage, site)):
        grouped.setdefault(str(level), {}).setdefault(str(place), []).append(index)
    return {level: {place: np.asarray(indexes, dtype=int) for place, indexes in places.items()} for level, places in grouped.items()}
