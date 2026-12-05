"""FC4 for Study H: pyseer LMM and Firth logit on CRyPTIC rule-negatives.

Label: post-hoc-informed development (after Studies F and G).
The Stage-2 locked model is not fit and is not an exposure. PCs are covariates
in the Firth model only.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pyseer
from pyseer.fastlmm.lmm_cov import LMM
from pyseer.lmm import fit_lmm_block

from core.paths import RAW, ROOT, assert_development_path
from core.timeutil import now_stamps
from eval.studyh_firth import firth_logit, one_sided_p
from scripts.studyg_gate0 import _predictions
from scripts.studyg_run import _cohort
from scripts.studyh_snps import OUT, _etha_alleles, cohort_ids

LABEL = "post-hoc-informed development (after Studies F and G)"


def _rule_negative(ids: list[str]) -> pd.DataFrame:
    from features.studyg import EthCatalogue, load_eth_mutations, route_table, stage1_calls

    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    routed = route_table(load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet")))
    called = stage1_calls(routed, catalogue)
    failed = set(_predictions().loc[lambda frame: frame["PREDICTION"].eq("F"), "UNIQUEID"])
    cohort = _cohort(called, failed)
    cohort = cohort.loc[~cohort["catalogue_f"]].copy()
    pred = _predictions()
    cohort = cohort.merge(pred, on="UNIQUEID", how="left")
    order = {sample: index for index, sample in enumerate(ids)}
    cohort["row"] = cohort["UNIQUEID"].map(order)
    if cohort["row"].isna().any():
        raise RuntimeError("A cohort isolate is missing from the SNP matrix.")
    cohort = cohort.sort_values("row").reset_index(drop=True)
    neg = cohort.loc[cohort["PREDICTION"].astype(str).ne("R")].copy()
    return neg


def _lmm_beta(kinship: np.ndarray, outcome: np.ndarray, exposure: np.ndarray) -> dict:
    if float(np.std(exposure)) == 0 or len(np.unique(outcome)) < 2:
        return {"beta": float("nan"), "se": float("nan"), "p_onesided": float("nan"), "h2": np.nan, "converged": False}
    factor = float(len(outcome)) / float(np.diag(kinship).sum())
    kernel = np.array(kinship, dtype=float, copy=True)
    if np.isfinite(factor) and abs(factor - 1.0) > 1e-15:
        kernel *= factor
    model = LMM(X=np.ones((len(outcome), 1)), Y=outcome.reshape(-1, 1), K=kernel, G=None, inplace=True)
    found = model.findH2()
    fitted = fit_lmm_block(model, found["h2"], exposure.reshape(-1, 1).astype(float))
    beta = float(fitted["beta"][0])
    se = float(fitted["bse"][0])
    return {"beta": beta, "se": se, "p_onesided": one_sided_p(beta, se), "h2": float(found["h2"]), "converged": True}


def _site_dummies(sites: pd.Series, minimum: int) -> tuple[np.ndarray, list[str]]:
    counts = sites.value_counts()
    collapsed = sites.where(sites.map(counts) >= minimum, "other")
    levels = sorted(collapsed.unique())
    used = levels[1:]
    columns = [collapsed.eq(level).to_numpy(dtype=float) for level in used]
    if not columns:
        return np.zeros((len(sites), 0)), []
    return np.column_stack(columns), used


def _firth_beta(outcome: np.ndarray, exposure: np.ndarray, pcs: np.ndarray, sites: pd.Series) -> dict:
    if float(np.std(exposure)) == 0 or len(np.unique(outcome)) < 2:
        return {"beta": float("nan"), "se": float("nan"), "p_onesided": float("nan"), "h2": np.nan, "converged": False}
    dummies, _ = _site_dummies(sites, 30)
    design = np.column_stack([np.ones(len(outcome)), exposure.astype(float), pcs, dummies])
    keep = np.ones(design.shape[1], dtype=bool)
    keep[2:] = design[:, 2:].std(axis=0) > 1e-8
    fit = firth_logit(design[:, keep], outcome)
    beta = float(fit["beta"][1])
    se = float(fit["se"][1])
    return {"beta": beta, "se": se, "p_onesided": one_sided_p(beta, se), "h2": np.nan, "converged": bool(fit["converged"])}


def _record(rows, model, exposure, masked, stratum, outcome, fitted):
    rows.append(
        {
            "model": model,
            "exposure": exposure,
            "masked": masked,
            "stratum": stratum,
            "n": int(len(outcome)),
            "n_r": int(outcome.sum()),
            "beta": fitted["beta"],
            "se": fitted["se"],
            "p_onesided": fitted["p_onesided"],
            "h2": fitted["h2"],
            "converged": fitted["converged"],
            "label": LABEL,
            "pyseer_version": pyseer.__version__,
        }
    )


def main():
    bundle = np.load(OUT / "core_snps.npz", allow_pickle=True)
    matrix = bundle["matrix"]
    ids = [str(item) for item in bundle["ids"].tolist()]
    core = bundle["core"]
    neg = _rule_negative(ids)
    rows_idx = neg["row"].to_numpy(dtype=int)
    names, presence, weights = _etha_alleles(ids)
    mask = pd.read_csv(OUT / "mask_cryptic.csv")
    if mask["allele"].tolist() != names:
        raise RuntimeError("The mask allele order does not match the presence matrix.")
    restricted = mask["clade_restricted_fitch"].to_numpy(dtype=bool)
    present = presence[rows_idx]
    weight = weights
    exposures = {
        ("i_any_uncatalogued_nonsyn", False): present.any(axis=1).astype(float),
        ("i_any_uncatalogued_nonsyn", True): present[:, ~restricted].any(axis=1).astype(float) if (~restricted).any() else np.zeros(len(neg)),
        ("ii_blosum_sum", False): present.astype(float) @ weight,
        ("ii_blosum_sum", True): present[:, ~restricted].astype(float) @ weight[~restricted] if (~restricted).any() else np.zeros(len(neg)),
    }
    outcome = neg["y"].to_numpy(dtype=float)
    pcs = pd.read_csv(OUT / "genotype_pcs20.csv")
    pcs = pcs.set_index("UNIQUEID").loc[neg["UNIQUEID"].astype(str), [f"PC{i}" for i in range(1, 21)]].to_numpy(dtype=float)
    genotype = matrix[rows_idx][:, core].astype(float)
    kinship = genotype @ genotype.T
    sites = neg["SITEID"].astype(str)
    lineage = neg["LINEAGE_CODE"].astype(str).to_numpy()
    rows: list[dict] = []
    for (name, masked), exposure in exposures.items():
        print("lmm", name, masked, flush=True)
        _record(rows, "pyseer_lmm", name, masked, "pooled", outcome, _lmm_beta(kinship, outcome, exposure))
        print("firth", name, masked, flush=True)
        _record(rows, "firth", name, masked, "pooled", outcome, _firth_beta(outcome, exposure, pcs, sites))
        if name == "i_any_uncatalogued_nonsyn" and masked:
            for level in ("L2", "L4"):
                part = lineage == level
                print("lineage", level, int(part.sum()), flush=True)
                _record(
                    rows,
                    "pyseer_lmm",
                    name,
                    True,
                    level,
                    outcome[part],
                    _lmm_beta(kinship[np.ix_(part, part)], outcome[part], exposure[part]),
                )
                _record(
                    rows,
                    "firth",
                    name,
                    True,
                    level,
                    outcome[part],
                    _firth_beta(outcome[part], exposure[part], pcs[part], sites.iloc[np.flatnonzero(part)].reset_index(drop=True)),
                )
    frame = pd.DataFrame(rows)
    needed = frame[
        frame["exposure"].eq("i_any_uncatalogued_nonsyn")
        & frame["masked"].eq(True)
        & frame["stratum"].eq("pooled")
        & frame["model"].isin(["pyseer_lmm", "firth"])
    ]
    slopes = frame[
        frame["exposure"].eq("i_any_uncatalogued_nonsyn")
        & frame["masked"].eq(True)
        & frame["stratum"].isin(["L2", "L4"])
        & frame["model"].isin(["pyseer_lmm", "firth"])
    ]
    pooled_ok = (
        len(needed) == 2
        and bool((needed["beta"] > 0).all())
        and bool((needed["p_onesided"] < 0.025).all())
        and bool(needed["converged"].all())
    )
    slopes_ok = len(slopes) == 4 and bool((slopes["beta"] > 0).all()) and bool(slopes["converged"].all())
    passed = bool(pooled_ok and slopes_ok)
    frame["fc4_pass"] = passed
    frame.to_csv(OUT / "FC4.csv", index=False)
    counts = neg.groupby("LINEAGE_CODE").size().to_dict()
    resistant = neg.groupby("LINEAGE_CODE")["y"].sum().to_dict()
    text = [
        "# FC4",
        "",
        f"Label: {LABEL}.",
        "",
        "No causal or clinical claim. The locked Stage-2 model was not fit. Exposure (ii) is the BLOSUM62 sum over the same uncatalogued ethA non-synonymous alleles, not a logistic score trained on the ethionamide label.",
        "",
        f"Rule-negatives are CRyPTIC PREDICTIONS calls other than R, on the catalogue-F-excluded L1–L4 cohort. n = {len(neg)}. By lineage: {counts}. Resistant counts: {resistant}.",
        "",
        f"pyseer {pyseer.__version__} linear mixed model, kinship K = GGᵀ from the core SNPs with AMR loci removed, scaled as pyseer.initialise_lmm scales it. One-sided p is the Wald tail, not pyseer's two-sided F p.",
        "",
        "Firth logit uses PC1–20 and site indicators. Sites with fewer than 30 rule-negatives are merged into other.",
        "",
        f"Pooled masked exposure (i) meets β > 0 and one-sided p < 0.025 in both models: {pooled_ok}.",
        f"Masked exposure (i) slopes are positive in L2 and L4 in both models: {slopes_ok}.",
        f"FC4 pass: {passed}.",
        "",
        f"Stamps: {now_stamps()}.",
        "",
    ]
    (OUT / "FC4_report.md").write_text("\n".join(text))
    (OUT / "FC4_pass.json").write_text(json.dumps({"pass": passed, "n": int(len(neg)), "by_lineage": counts, "resistant": resistant}, indent=2) + "\n")
    print("FC4", passed, flush=True)


if __name__ == "__main__":
    main()
