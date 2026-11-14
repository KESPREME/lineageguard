"""Freeze the Study H Part 2 models on CRyPTIC.

Label: post-hoc-informed development (after Studies F and G).
No external label is read. The threshold is not chosen on an external set.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from core.paths import ROOT, assert_development_path
from core.timeutil import now_stamps
from eval.studyf import truncation_weight
from features.blosum62 import blosum62
from features.matrix import passes_allele_frequency
from features.studyg import load_structure, parse_route
from scripts.studyh_fc4 import _rule_negative
from scripts.studyh_snps import OUT as O0
from scripts.studyh_snps import _etha_alleles

LOCKED = ROOT / "outputs" / "studyH" / "locked"
COLUMNS = [
    "lof",
    "promoter",
    "conv_nonsyn",
    "clade_nonsyn",
    "conv_blosum",
    "clade_blosum",
    "conv_dosage",
    "clade_dosage",
    "conv_min_rsa",
    "clade_min_rsa",
    "conv_min_dist",
    "clade_min_dist",
    "inh_fab",
]
UNSPLIT = ["lof", "promoter", "nonsyn", "blosum", "dosage", "min_rsa", "min_dist", "inh_fab"]
LABEL = "post-hoc-informed development (after Studies F and G)"


def lineage_tau(scores: np.ndarray, lineage: np.ndarray, susceptible: np.ndarray) -> tuple[float, dict]:
    """Maximum over lineages of the 0.99 quantile of rule-negative susceptible scores."""
    per = {}
    for level in ("L1", "L2", "L3", "L4"):
        part = scores[(lineage == level) & susceptible]
        per[level] = float(np.quantile(part, 0.99)) if part.size else float("nan")
    finite = [value for value in per.values() if value == value]
    return max(finite), per


def _design(frame: pd.DataFrame, columns: list[str]) -> np.ndarray:
    return frame[columns].to_numpy(dtype=float)


def _fit(frame: pd.DataFrame, y: np.ndarray, columns: list[str]) -> dict:
    x = _design(frame, columns)
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    scale[scale < 1e-8] = 1.0
    model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=400)
    model.fit((x - center) / scale, y)
    scores = model.decision_function((x - center) / scale)
    return {"model": model, "center": center, "scale": scale, "columns": columns, "scores": scores}


def _features(ids: list[str], restricted: set[str]) -> pd.DataFrame:
    from features.studyg import EthCatalogue, load_eth_mutations, route_table

    from core.paths import RAW

    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    routed = route_table(load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet")))
    structure = load_structure(ROOT / "prereg" / "g_structure" / "AF-P9WNF9-F1_v6_residues.csv")
    index = {sample: i for i, sample in enumerate(ids)}
    rows = {name: np.zeros(len(ids)) for name in COLUMNS}
    rsa_conv = np.full(len(ids), np.inf)
    rsa_clade = np.full(len(ids), np.inf)
    dist_conv = np.full(len(ids), np.inf)
    dist_clade = np.full(len(ids), np.inf)
    for record in routed.itertuples(index=False):
        isolate = index.get(str(record.UNIQUEID))
        if isolate is None or record.is_null or record.is_minor:
            continue
        if not passes_allele_frequency(float(record.frs) if record.frs == record.frs else float("nan"), False, False, 0.75):
            continue
        route = parse_route(record.GENE, record.base)
        if record.GENE == "ethA" and record.kind in {"nonsense", "frameshift", "start_loss", "gene_deletion"}:
            rows["lof"][isolate] += truncation_weight(route.codon, 489, start_loss=record.kind == "start_loss" or route.codon is None)
        if record.GENE == "ethA" and record.kind == "upstream_indel":
            rows["promoter"][isolate] = 1.0
        if record.GENE in {"inhA", "fabG1"} and record.kind in {"missense", "inframe_indel"} and (route.gene, route.base) not in catalogue.tokens:
            rows["inh_fab"][isolate] += 1.0
        if record.GENE != "ethA" or record.kind not in {"missense", "inframe_indel"}:
            continue
        if (route.gene, route.base) in catalogue.tokens:
            continue
        clade = str(record.base) in restricted
        prefix = "clade" if clade else "conv"
        rows[f"{prefix}_nonsyn"][isolate] += 1.0
        if record.kind == "missense" and len(str(record.base)) >= 2:
            score = blosum62(str(record.base)[0], str(record.base)[-1])
            rows[f"{prefix}_blosum"][isolate] += 0.0 if score is None else float(score)
            dosage = 1.0 if record.frs != record.frs else float(record.frs)
            rows[f"{prefix}_dosage"][isolate] += dosage
        if route.codon is not None and int(route.codon) in structure.index:
            rsa = float(structure.loc[int(route.codon), "rsa"])
            dist = float(structure.loc[int(route.codon), "ca_distance_to_binding_site_A"])
            if clade:
                rsa_clade[isolate] = min(rsa_clade[isolate], rsa)
                dist_clade[isolate] = min(dist_clade[isolate], dist)
            else:
                rsa_conv[isolate] = min(rsa_conv[isolate], rsa)
                dist_conv[isolate] = min(dist_conv[isolate], dist)
    for target, source in (
        ("conv_min_rsa", rsa_conv),
        ("clade_min_rsa", rsa_clade),
        ("conv_min_dist", dist_conv),
        ("clade_min_dist", dist_clade),
    ):
        present = np.isfinite(source)
        rows[target][present] = source[present]
    frame = pd.DataFrame(rows)
    frame["nonsyn"] = frame["conv_nonsyn"] + frame["clade_nonsyn"]
    frame["blosum"] = frame["conv_blosum"] + frame["clade_blosum"]
    frame["dosage"] = frame["conv_dosage"] + frame["clade_dosage"]
    both_rsa = np.minimum(np.where(np.isfinite(rsa_conv), rsa_conv, np.inf), np.where(np.isfinite(rsa_clade), rsa_clade, np.inf))
    both_dist = np.minimum(np.where(np.isfinite(dist_conv), dist_conv, np.inf), np.where(np.isfinite(dist_clade), dist_clade, np.inf))
    frame["min_rsa"] = np.where(np.isfinite(both_rsa), both_rsa, 0.0)
    frame["min_dist"] = np.where(np.isfinite(both_dist), both_dist, 0.0)
    return frame


def _save(name: str, payload: dict) -> str:
    path = LOCKED / name
    joblib.dump(payload, path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return digest


def _spend(scores: np.ndarray, y: np.ndarray, lineage: np.ndarray, tau: float) -> list[dict]:
    rows = []
    susceptible = y == 0
    for level in ("L1", "L2", "L3", "L4"):
        part = (lineage == level) & susceptible
        flagged = scores[part] >= tau
        rows.append({"lineage": level, "n_s": int(part.sum()), "flagged_s": int(flagged.sum()), "spend": float(flagged.mean()) if part.any() else float("nan")})
    return rows


def main():
    LOCKED.mkdir(parents=True, exist_ok=True)
    bundle = np.load(O0 / "core_snps.npz", allow_pickle=True)
    ids = [str(item) for item in bundle["ids"].tolist()]
    neg = _rule_negative(ids)
    order = {sample: i for i, sample in enumerate(ids)}
    names, _, _ = _etha_alleles(ids)
    mask = pd.read_csv(O0 / "mask_cryptic.csv")
    fitch = set(mask.loc[mask["clade_restricted_fitch"].astype(bool), "allele"].astype(str))
    knn = set(mask.loc[mask["clade_restricted_knn"].astype(bool), "allele"].astype(str))
    built = _features(ids, fitch)
    knn_built = _features(ids, knn)
    rows = neg["row"].to_numpy(dtype=int)
    frame = built.iloc[rows].reset_index(drop=True)
    knn_frame = knn_built.iloc[rows].reset_index(drop=True)
    y = neg["y"].to_numpy(dtype=int)
    lineage = neg["LINEAGE_CODE"].astype(str).to_numpy()
    fitted = _fit(frame, y, COLUMNS)
    unsplit = _fit(frame, y, UNSPLIT)
    knn_fit = _fit(knn_frame, y, COLUMNS)
    tau, per = lineage_tau(fitted["scores"], lineage, y == 0)
    payloads = {}
    for key, fit, columns in (
        ("fitch", fitted, COLUMNS),
        ("unsplit", unsplit, UNSPLIT),
        ("knn", knn_fit, COLUMNS),
    ):
        payloads[key] = {
            "model": fit["model"],
            "center": fit["center"],
            "scale": fit["scale"],
            "columns": columns,
            "tau": tau,
            "label": LABEL,
        }
    digests = {
        "model_fitch.joblib": _save("model_fitch.joblib", payloads["fitch"]),
        "model_unsplit.joblib": _save("model_unsplit.joblib", payloads["unsplit"]),
        "model_knn.joblib": _save("model_knn.joblib", payloads["knn"]),
    }
    lolo = []
    for held in ("L1", "L2", "L3", "L4"):
        train = lineage != held
        refit = _fit(frame.loc[train], y[train], COLUMNS)
        lolo.append({"held": held, "tau": tau, "rule": "frozen tau from the all-lineage fit", **{row["lineage"]: row["spend"] for row in _spend(refit["scores"], y[train], lineage[train], tau)}})
        held_rows = lineage == held
        held_scores = refit["model"].decision_function(( _design(frame.loc[held_rows], COLUMNS) - refit["center"]) / refit["scale"])
        susceptible = y[held_rows] == 0
        lolo[-1]["held_spend"] = float((held_scores[susceptible] >= tau).mean()) if susceptible.any() else float("nan")
        lolo[-1]["held_n_s"] = int(susceptible.sum())
    record = {
        "label": LABEL,
        "s": 0.01,
        "tau": tau,
        "lineage_quantiles": per,
        "sha256": digests,
        "coefficients_standardized": {
            "fitch": dict(zip(COLUMNS, map(float, fitted["model"].coef_.ravel()))),
            "unsplit": dict(zip(UNSPLIT, map(float, unsplit["model"].coef_.ravel()))),
            "knn": dict(zip(COLUMNS, map(float, knn_fit["model"].coef_.ravel()))),
        },
        "intercept": {"fitch": float(fitted["model"].intercept_[0]), "unsplit": float(unsplit["model"].intercept_[0]), "knn": float(knn_fit["model"].intercept_[0])},
        "in_sample_spend": _spend(fitted["scores"], y, lineage, tau),
        "lolo_spend": lolo,
        "n": int(len(neg)),
        "n_r": int(y.sum()),
        "fitch_restricted_alleles": sorted(fitch),
        "knn_restricted_alleles": sorted(knn),
        "gemme": "not installed; the GEMME sensitivity model was not fit",
        "stamps": now_stamps(),
    }
    def _jsonable(value):
        if isinstance(value, float) and value != value:
            return None
        if isinstance(value, dict):
            return {key: _jsonable(item) for key, item in value.items()}
        if isinstance(value, list):
            return [_jsonable(item) for item in value]
        return value

    (LOCKED / "lock.json").write_text(json.dumps(_jsonable(record), indent=2) + "\n")
    print(json.dumps({"tau": tau, "quantiles": per, "sha256": digests, "in_sample_spend": record["in_sample_spend"]}, indent=2))


if __name__ == "__main__":
    main()
