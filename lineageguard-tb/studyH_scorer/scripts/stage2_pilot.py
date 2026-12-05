"""Development pilot on the fold_L4 source side, after the position join and the identity grid.

Does not import the sealer and does not open a sealed file. L4 labels are not read.
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import yaml
from sklearn.exceptions import ConvergenceWarning

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.config import study_config  # noqa: E402
from core.paths import RAW, ROOT as REPO  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.folds import load_source  # noqa: E402
from editors.grid import e4_e5_from_e3_blocks, l_versus_b0, score_deterministic_grids  # noqa: E402
from editors.llm_editor import run_llm_editor  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.pack import editor_pack, source_statistics, stratum_codes  # noqa: E402
from features.structure import rpoB_ligand_distances  # noqa: E402
from features.who_map import load_genome, loci_from_config  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from models.splits import inner_splits  # noqa: E402
from pilot.diagnostics import brier_cells, editable_mass, murphy, oracle_path, resistant_gap  # noqa: E402
from postprocess.apply import apply_p  # noqa: E402
from postprocess.intercept import fit_platt, mean_logit_correction, refit_intercept, sigmoid  # noqa: E402
from eval.metrics import brier, macro_brier  # noqa: E402

# 100 minus the WHO-reported Group 1+2 sensitivity at the 25% allele-frequency
# threshold (protocol section 0). These are not phenotype prevalences.
WHO_MISS_FRACTION = {
    "RIF": {"L1": 0.138, "L2": 0.040, "L3": 0.074, "L4": 0.088},
    "INH": {"L1": 0.109, "L2": 0.045, "L3": 0.095, "L4": 0.098},
}


def _jsonable(value):
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, (np.floating, float)):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    return value


def _grades(drug: str) -> dict:
    payload = json.loads((REPO / "outputs" / "stage2" / "who_token_grades.json").read_text(encoding="utf-8"))
    lookup = {}
    for key, record in payload.items():
        drug_name, gene, mutation = key.split("|", 2)
        if drug_name == drug:
            lookup[(drug_name, gene, mutation)] = record
    return lookup


def _mutations(genes: list[str], sample_ids: set[str]) -> pd.DataFrame:
    table = ds.dataset(RAW / "cryptic" / "MUTATIONS.parquet").to_table(
        columns=[
            "UNIQUEID",
            "GENE",
            "MUTATION",
            "REF",
            "ALT",
            "FRS",
            "IS_NULL",
            "IS_MINOR",
            "AMINO_ACID_NUMBER",
            "INDEL_LENGTH",
        ],
        filter=ds.field("GENE").isin(genes),
    )
    frame = table.to_pandas()
    if "UNIQUEID" not in frame.columns or "GENE" not in frame.columns:
        frame = frame.reset_index()
    return frame[frame["UNIQUEID"].astype(str).isin(sample_ids)].copy()


def _fit(X, y, fit_kwargs, warnings_out: list[dict], *, where: str):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        beta, intercept = fit_logistic(X, y, **fit_kwargs)
    for item in caught:
        if issubclass(item.category, ConvergenceWarning):
            warnings_out.append({"where": where, "message": str(item.message)})
    return beta, intercept


def _gap(built: dict) -> dict:
    features = built["features"]
    grades = features["grade_after_rules"].astype(str)
    group = np.flatnonzero(grades.isin(["1", "2"]).to_numpy())
    protected = np.flatnonzero(features["protected"].to_numpy(dtype=bool))
    return {
        "no_group_1_or_2": resistant_gap(built["X"], built["y"], built["lineage"], group),
        "no_protected_feature": resistant_gap(built["X"], built["y"], built["lineage"], protected),
    }


def _predict_mode(mode, X_train, y_train, X_val, beta, original_beta, original_intercept):
    offset = X_val @ beta
    if mode == "source_intercept_mle":
        intercept = refit_intercept(X_train @ beta, y_train)
        return sigmoid(intercept + offset)
    if mode == "mean_logit":
        intercept = mean_logit_correction(
            original_intercept, original_beta, beta, X_train.mean(axis=0)
        )
        return sigmoid(intercept + offset)
    decision_train = X_train @ beta
    intercept, slope = fit_platt(decision_train, y_train)
    return sigmoid(intercept + slope * offset)


def _block_rows(features: pd.DataFrame, block: str, beta: np.ndarray, X_val, y_val, lineage_name: str) -> dict:
    part = features[features["block_id"].astype(str) == block]
    indexes = part.index.to_numpy()
    present = X_val[:, indexes].sum(axis=1) > 0 if len(indexes) else np.zeros(len(y_val), dtype=bool)
    carriers = int(present.sum())
    resistant = int(y_val[present].sum()) if carriers else 0
    return {
        "block_id": block,
        "genes": sorted(set(part["gene"].dropna().astype(str))),
        "mutations": sorted(set(part["mutation"].dropna().astype(str))),
        "consequences": sorted(set(part["consequence"].astype(str))),
        "grades_after_rules": sorted(set(part["grade_after_rules"].astype(str))),
        "beta_sum": float(beta[indexes].sum()) if len(indexes) else 0.0,
        "carriers_in_pseudo_target": carriers,
        "resistant_fraction_among_carriers": None if carriers == 0 else resistant / carriers,
        "pseudo_target": lineage_name,
    }


def run_drug(drug: str, study: dict, genome: str, loci: dict, distances: dict | None) -> dict:
    source = load_source(drug, "L4")
    if (source["LINEAGE_CODE"] == "L4").any():
        raise RuntimeError("fold_L4 source contains L4.")
    genes = [item["gene"] for item in study["loci"][drug]]
    mutations = _mutations(genes, set(source["UNIQUEID"].astype(str)))
    classes = yaml.safe_load((REPO / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    grades = _grades(drug)
    fit_kwargs = {
        "C": 1.0,
        "l1_ratio": 0.5,
        "max_iter": int(study["model"]["max_iter"]),
        "tol": float(study["model"]["tol"]),
        "seed": int(study["model"]["seed"]),
    }
    warning_log: list[dict] = []
    matrices = {}
    for threshold in (0.75, 0.25):
        matrices[threshold] = build_matrix(
            mutations,
            source,
            drug=drug,
            grades=grades,
            gene_classes=gene_classes,
            pocket_distance=distances if drug == "RIF" else None,
            af_threshold=threshold,
            min_carriers=int(study["features"]["min_carriers"]),
            linkage_r=float(study["features"]["linkage_abs_r"]),
            genes=genes,
            loci=loci,
            genome=genome,
        )
    built = matrices[0.75]
    X, y, lineage = built["X"], built["y"], built["lineage"]
    features = built["features"].reset_index(drop=True)
    block_ids = features["block_id"].astype(str).tolist()
    protected = set(features.loc[features["protected"].astype(bool), "block_id"].astype(str))
    print(f"{drug} features {features.shape[0]} protected {int(features['protected'].sum())}", flush=True)
    splits = inner_splits(lineage, y, built["sample_block"], min_resistant=100)
    prepared = []
    print(f"{drug} fitting {len(splits)} inner models", flush=True)
    for train, val in splits:
        beta, _intercept = _fit(X[train], y[train], fit_kwargs, warning_log, where=f"{drug} inner")
        stats = source_statistics(X[train], y[train], lineage[train], beta, features)
        pack = editor_pack(features, stats)
        prepared.append({"train": train, "val": val, "beta": beta, "pack": pack, "X": X})
    grids = score_deterministic_grids(
        prepared,
        y,
        block_ids,
        protected,
        study["editor"]["e3"],
        e1_difference=float(study["editor"]["e1_lineage_difference_min"]),
        r1_seeds=200,
        r1_base_seed=int(study["model"]["seed"]),
    )
    selected = grids["E3"]["selected"]
    budget = 20 if selected.get("identity") else int(selected["B"])
    kappa = 0.25 if selected.get("identity") else float(selected["kappa"])
    tails = e4_e5_from_e3_blocks(
        prepared,
        y,
        block_ids,
        protected,
        grids["e3_selected_results_blocks"],
        fit_kwargs=fit_kwargs,
        budget_b=budget,
        kappa=kappa,
    )
    # Probabilities for the decomposition and for the three post-processors.
    print(f"{drug} E3 selected {selected}", flush=True)
    per_target = []
    oof_b0 = np.full(len(y), np.nan)
    oof_e3 = np.full(len(y), np.nan)
    modes = ("source_intercept_mle", "mean_logit", "platt")
    mode_brier = {mode: {"B0": [], "E3": []} for mode in modes}
    edited_detail = []
    for item, blocks in zip(prepared, grids["e3_selected_results_blocks"]):
        train, val = item["train"], item["val"]
        beta = item["beta"]
        names = sorted(set(lineage[val].tolist()))
        print(f"{drug} pseudo-target {names}", flush=True)
        original_intercept = refit_intercept(X[train] @ beta, y[train])
        edited = beta.copy()
        if not selected.get("identity"):
            from editors.deterministic import propose_e3
            from editors.grid import apply_proposal

            proposal = propose_e3(
                item["pack"], study["editor"]["e3"], threshold=selected["threshold"], multiplier=selected["multiplier"]
            )
            applied = apply_proposal(beta, block_ids, protected, proposal, X[train], selected)
            edited = applied["beta"]
        carries = X[val][:, features["protected"].to_numpy(dtype=bool)].sum(axis=1) > 0
        b0_probability = _predict_mode(
            "source_intercept_mle", X[train], y[train], X[val], beta, beta, original_intercept
        )
        e3_probability = _predict_mode(
            "source_intercept_mle", X[train], y[train], X[val], edited, beta, original_intercept
        )
        oof_b0[val] = b0_probability
        oof_e3[val] = e3_probability
        for mode in modes:
            for name, vector in (("B0", beta), ("E3", edited)):
                probability = _predict_mode(mode, X[train], y[train], X[val], vector, beta, original_intercept)
                mode_brier[mode][name].append(float(brier(y[val], probability)))
        oracles = [
            oracle_path(
                X[train],
                y[train],
                X[val],
                y[val],
                beta,
                block_ids,
                protected,
                kappa=value,
                max_edits=20,
            )
            for value in (0.1, 0.25, 0.5)
        ]
        loo = []
        full_brier = float(brier(y[val], e3_probability))
        groups: dict[str, list[int]] = {}
        for index, block in enumerate(block_ids):
            groups.setdefault(block, []).append(index)
        for block in blocks:
            trial = edited.copy()
            trial[groups[block]] = beta[groups[block]]
            without = _predict_mode(
                "source_intercept_mle", X[train], y[train], X[val], trial, beta, original_intercept
            )
            loo.append(
                {
                    **_block_rows(features, block, beta, X[val], y[val], ",".join(names)),
                    "delta_brier_all_minus_without": full_brier - float(brier(y[val], without)),
                }
            )
        per_target.append(
            {
                "pseudo_target": names,
                "n": int(len(val)),
                "resistant": int(y[val].sum()),
                "b0_brier": float(brier(y[val], b0_probability)),
                "e3_brier": full_brier,
                "e3_minus_b0_brier": full_brier - float(brier(y[val], b0_probability)),
                "brier_decomposition_b0": brier_cells(y[val], b0_probability, carries),
                "editable_mass": editable_mass(X[val], beta, ~features["protected"].to_numpy(dtype=bool)),
                "oracle": [
                    {
                        "kappa": item_oracle["kappa"],
                        "min_delta_brier": item_oracle["min_delta_brier"],
                        "at_budget": item_oracle["at_budget"],
                        "n_steps": len(item_oracle["steps"]) - 1,
                    }
                    for item_oracle in oracles
                ],
                "leave_one_edit_out": loo,
                "murphy": {
                    "B0": murphy(y[val], b0_probability),
                    "E3": murphy(y[val], e3_probability),
                },
            }
        )
        edited_detail.append({"pseudo_target": names, "blocks": loo})
    # E4, E5, C1 Murphy on the same splits, primary P only.
    # C1 is Platt fit on the pooled unedited out-of-fold decision, then applied per split.
    observed = np.isfinite(oof_b0)
    # Decision for Platt is the unedited linear predictor. Rebuild it.
    decision = np.full(len(y), np.nan)
    e4_probability = np.full(len(y), np.nan)
    e5_probability = np.full(len(y), np.nan)
    from models.logistic import fit_logistic as fit_again

    for item, blocks in zip(prepared, grids["e3_selected_results_blocks"]):
        train, val = item["train"], item["val"]
        decision[val] = X[val] @ item["beta"]
        if blocks:
            from editors.contract import validate_and_apply

            masked = validate_and_apply(
                item["beta"],
                block_ids,
                protected,
                [{"block_id": block, "scale": 0.0, "points": 1.0} for block in blocks],
                X[train],
                budget_b=max(budget, len(blocks), 1),
                kappa=kappa,
            )
            e4_probability[val] = _predict_mode(
                "source_intercept_mle", X[train], y[train], X[val], masked["beta"], item["beta"], 0.0
            )
            keep = np.array([block not in set(blocks) for block in block_ids])
            if keep.any() and len(np.unique(y[train])) > 1:
                beta_refit, intercept_refit = fit_again(X[train][:, keep], y[train], **fit_kwargs)
                full = np.zeros_like(item["beta"])
                full[np.flatnonzero(keep)] = beta_refit
                e5_probability[val] = sigmoid(intercept_refit + X[val] @ full)
            else:
                e5_probability[val] = oof_b0[val]
        else:
            e4_probability[val] = oof_b0[val]
            e5_probability[val] = oof_b0[val]
    platt_a, platt_b = fit_platt(decision[observed], y[observed])
    c1 = np.full(len(y), np.nan)
    c1[observed] = sigmoid(platt_a + platt_b * decision[observed])
    for record, item in zip(per_target, prepared):
        val = item["val"]
        record["murphy"]["E4"] = murphy(y[val], e4_probability[val])
        record["murphy"]["E5"] = murphy(y[val], e5_probability[val])
        record["murphy"]["C1"] = murphy(y[val], c1[val])
    covered = np.isfinite(oof_b0)
    per_lineage = {}
    for name in sorted(set(lineage[covered].tolist())):
        mask = covered & (lineage == name)
        per_lineage[str(name)] = float(brier(y[mask], oof_b0[mask]))
    b0_metrics = {"brier": float(brier(y[covered], oof_b0[covered])), "macro_brier": macro_brier(per_lineage), "per_lineage_brier": per_lineage}
    # The stub proposes no edits, so L is B0. The contrast is still reported.
    prompt = (REPO / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    stats_full_beta, _ = _fit(X, y, fit_kwargs, warning_log, where=f"{drug} full source")
    pack = editor_pack(features, source_statistics(X, y, lineage, stats_full_beta, features))
    llm = run_llm_editor(
        task_template=prompt,
        drug=drug,
        pack=pack,
        budget_b=10,
        kappa=0.25,
        n_runs=5,
        cache_dir=None,
        model_cfg={"backend": "stub", "snapshot_id": None, "temperature": 0},
    )
    contrast = l_versus_b0(b0_metrics, b0_metrics)
    contrast["stub_aggregated_edits"] = len(llm["aggregated"])
    contrast["stub_prompt_hash"] = llm["prompt_hash"]
    # max_iter 2000 check on the full source fit.
    long_kwargs = dict(fit_kwargs)
    long_kwargs["max_iter"] = 2000
    beta_long, _ = _fit(X, y, long_kwargs, warning_log, where=f"{drug} max_iter_2000")
    p_short = apply_p(X, y, stats_full_beta)["probability"]
    p_long = apply_p(X, y, beta_long)["probability"]
    watched = features[features["mutation"].isin(["L203L", "c-15t", "a-10c", "g-17t", "t-8c", "t-8a"])]
    return {
        "label": "DEV-ONLY",
        "not_a_study_result": True,
        "held_out_lineage_not_loaded": "L4",
        "source_rows": int(len(source)),
        "source_lineages": sorted(source["LINEAGE_CODE"].unique().tolist()),
        "stratum_codes": stratum_codes(lineage),
        "n_features": int(features.shape[0]),
        "n_protected": int(features["protected"].sum()),
        "n_blocks": int(features["block_id"].nunique()),
        "tokens_with_a_catalogue_grade": int((features["grade_catalogue"] != "unlisted").sum()),
        "watched_variants": watched[
            ["feature_id", "consequence", "grade_catalogue", "grade_after_rules", "protected", "carriers"]
        ].to_dict(orient="records"),
        "who_reported_miss_fraction_not_like_for_like": WHO_MISS_FRACTION[drug],
        "who_note": "100 minus the published Group 1+2 sensitivity at AF 25%. Not a prevalence and not computed on this cohort.",
        "resistant_without_catalogue_feature": {"af_0.75": _gap(matrices[0.75]), "af_0.25": _gap(matrices[0.25])},
        "grids": grids,
        "e4_e5": tails,
        "pseudo_targets": per_target,
        "p_variants_mean_brier": {
            mode: {name: float(np.mean(values)) for name, values in arms.items()} for mode, arms in mode_brier.items()
        },
        "s1_L_versus_B0": contrast,
        "convergence_warnings": warning_log,
        "max_iter_2000": {
            "max_abs_coef_difference": float(np.max(np.abs(stats_full_beta - beta_long))),
            "brier_at_200": float(brier(y, p_short)),
            "brier_at_2000": float(brier(y, p_long)),
        },
        "selected_e3_is_worse_than_identity": bool(
            (not selected.get("identity"))
            and grids["E3"]["selected_mean_brier"] > grids["E3"]["identity_mean_brier"] + 1e-12
        ),
    }


def main() -> None:
    study = study_config()
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    loci = loci_from_config(study)
    distances = rpoB_ligand_distances(RAW / "cryptic" / "NC_000962.3.fasta", RAW / "pdb" / "5uhc.cif")
    report = {"stamps": now_stamps(), "sealed_files_opened": False, "drugs": {}}
    for drug in ("RIF", "INH"):
        print(f"pilot {drug}", flush=True)
        report["drugs"][drug] = run_drug(drug, study, genome, loci, distances)
        selected = report["drugs"][drug]["grids"]["E3"]["selected"]
        print(
            drug,
            "E3",
            selected,
            "worse",
            report["drugs"][drug]["selected_e3_is_worse_than_identity"],
            flush=True,
        )
    path = REPO / "outputs" / "stage2" / "pilot_fold_L4.json"
    path.write_text(json.dumps(_jsonable(report), indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
