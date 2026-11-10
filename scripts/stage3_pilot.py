"""Fold-local development pilot after the mapping fix and the common action space.

Label use is the source side of one held-out fold. The caller names that fold.
fold_L1 is refused by load_source. No sealed file is opened. No LLM is called.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.config import study_config  # noqa: E402
from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.folds import load_source  # noqa: E402
from editors.action_space import ActionSpace  # noqa: E402
from editors.deterministic import propose_e3  # noqa: E402
from editors.grid import (  # noqa: E402
    apply_proposal,
    e3_grid,
    e4_e5_from_e3_blocks,
    score_deterministic_grids,
    select_family,
)
from eval.metrics import brier  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from features.structure import rpoB_ligand_distances  # noqa: E402
from features.who_map import load_genome, loci_from_config  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from models.splits import assert_blocks_disjoint  # noqa: E402
from pilot.diagnostics import beam_oracle, brier_cells, murphy, oracle_path  # noqa: E402
from postprocess.intercept import fit_platt, refit_intercept, sigmoid  # noqa: E402
from scripts.stage2_pilot import _fit, _gap, _jsonable, _mutations, _predict_mode  # noqa: E402

COMMON = ActionSpace()
LEGACY = ActionSpace(legacy_group45_only=True)


def _grades(drug: str) -> dict:
    payload = json.loads((ROOT / "outputs" / "stage3" / "who_token_grades.json").read_text(encoding="utf-8"))
    lookup = {}
    for key, record in payload.items():
        drug_name, gene, mutation = key.split("|", 2)
        if drug_name == drug:
            lookup[(drug_name, gene, mutation)] = record
    return lookup


def _collision_index() -> dict:
    payload = json.loads((ROOT / "outputs" / "stage3" / "collision_index.json").read_text(encoding="utf-8"))
    index = {}
    for key, claims in payload.items():
        drug, gene, mutation = key.split("|")
        fixed = []
        for claim in claims:
            item = dict(claim)
            item["allele_key"] = tuple(item["allele_key"])
            fixed.append(item)
        index[(drug, gene, mutation)] = fixed
    return index


def _eligible_splits(lineage, y, blocks, eligible: list[str]):
    pairs = []
    for name in eligible:
        val = np.flatnonzero(lineage == name)
        train = np.flatnonzero(lineage != name)
        if len(val) == 0 or len(train) == 0:
            continue
        assert_blocks_disjoint(blocks[train], blocks[val])
        pairs.append((train, val))
    return pairs


def _propose(pack, config, point):
    if point.get("identity"):
        return []
    return propose_e3(
        pack,
        config,
        threshold=point.get("threshold"),
        multiplier=point.get("multiplier"),
        group3_threshold=point.get("group3_threshold"),
        group3_multiplier=point.get("group3_multiplier"),
    )


def _annotate(step: dict, pack_by_block: dict, features: pd.DataFrame, beta: np.ndarray) -> dict:
    block = step.get("block")
    if block is None:
        return step
    row = pack_by_block.get(block, {})
    part = features[features["block_id"].astype(str) == block]
    beta_sum = float(beta[part.index.to_numpy()].sum()) if len(part) else 0.0
    grades = [str(grade) for grade in row.get("grade_after_rules", [])]
    if row.get("protected"):
        grade_class = "protected"
    elif grades and all(grade in {"4", "5"} for grade in grades):
        grade_class = "group45_or_silent"
    else:
        grade_class = "group3_unlisted_or_pooled"
    return {
        **step,
        "grade_class": grade_class,
        "consequence": row.get("consequences"),
        "beta_sign": "negative" if beta_sum < 0 else "positive" if beta_sum > 0 else "zero",
        "beta_sum": beta_sum,
        "carriers": row.get("carriers"),
        "stratum_carrier_fraction": row.get("stratum_carrier_fraction"),
    }


def _uniform(beta, block_ids, pack, X_train, y_train, X_val, y_val, scale: float) -> dict:
    trial = np.array(beta, dtype=float, copy=True)
    groups: dict[str, list[int]] = {}
    for index, block in enumerate(block_ids):
        groups.setdefault(block, []).append(index)
    edited = 0
    for row in pack:
        if scale in COMMON.attenuation_scales(row):
            trial[groups[row["block_id"]]] = scale * beta[groups[row["block_id"]]]
            edited += 1
    probability = _predict_mode("source_intercept_mle", X_train, y_train, X_val, trial, beta, 0.0)
    base = _predict_mode("source_intercept_mle", X_train, y_train, X_val, beta, beta, 0.0)
    return {
        "scale": scale,
        "blocks_edited": edited,
        "brier": float(brier(y_val, probability)),
        "b0_brier": float(brier(y_val, base)),
        "budget_and_kappa_not_applied": True,
    }


def _nested(prepared, y, block_ids, protected, config) -> list[dict]:
    out = []
    for hold in range(len(prepared)):
        others = [item for index, item in enumerate(prepared) if index != hold]
        if not others:
            continue
        selected = select_family(
            others,
            y,
            block_ids,
            protected,
            e3_grid(),
            lambda pack, point: _propose(pack, config, point),
        )
        point = selected["selected"]
        item = prepared[hold]
        proposal = _propose(item["pack"], config, point)
        allowed = COMMON.by_block(item["pack"])
        applied = apply_proposal(
            item["beta"], block_ids, protected, proposal, item["X"][item["train"]], point, allowed
        )
        probability = _predict_mode(
            "source_intercept_mle",
            item["X"][item["train"]],
            y[item["train"]],
            item["X"][item["val"]],
            applied["beta"],
            item["beta"],
            0.0,
        )
        base = _predict_mode(
            "source_intercept_mle",
            item["X"][item["train"]],
            y[item["train"]],
            item["X"][item["val"]],
            item["beta"],
            item["beta"],
            0.0,
        )
        names = sorted(set(item["lineage"][item["val"]].tolist()))
        out.append(
            {
                "scored_on": names,
                "selected_on_the_other_pseudo_targets": point,
                "selected_mean_brier_on_the_selection_folds": selected["selected_mean_brier"],
                "b0_brier": float(brier(y[item["val"]], base)),
                "e3_brier": float(brier(y[item["val"]], probability)),
                "e3_minus_b0": float(brier(y[item["val"]], probability) - brier(y[item["val"]], base)),
            }
        )
    return out


def _rank(e3_brier: float, seed_briers: list[float]) -> dict:
    better = sum(1 for value in seed_briers if value < e3_brier - 1e-15)
    return {
        "e3_mean_brier": e3_brier,
        "r1_seeds": len(seed_briers),
        "seeds_with_lower_brier_than_e3": better,
        "rank_1_is_best": better + 1,
    }


def score_fold(drug: str, held_out: str, eligible: list[str], label: str, shared: dict) -> dict:
    source = shared["source"]
    lineage = shared["lineage"]
    y = shared["y"]
    built = shared["built"]
    splits = _eligible_splits(lineage, y, built["sample_block"], eligible)
    features = shared["features"]
    block_ids = shared["block_ids"]
    protected = shared["protected"]
    X = shared["X"]
    fit_kwargs = shared["fit_kwargs"]
    warnings = shared["warnings"]
    prepared = []
    for train, val in splits:
        # Vocabulary is the training lineages only. Columns that exist solely
        # in the pseudo-target are not in this matrix because the matrix was
        # built on the whole source; those columns are dropped here.
        train_lineages = set(lineage[train].tolist())
        keep_rows = np.isin(lineage, list(train_lineages))
        # A column with no carrier in the training lineages is target-only.
        train_carriers = X[train].sum(axis=0)
        keep_columns = train_carriers >= int(shared["min_carriers"])
        if not keep_columns.any():
            keep_columns = np.ones(X.shape[1], dtype=bool)
        X_use = X[:, keep_columns]
        features_use = features.iloc[np.flatnonzero(keep_columns)].reset_index(drop=True)
        block_use = features_use["block_id"].astype(str).tolist()
        protected_use = set(features_use.loc[features_use["protected"].astype(bool), "block_id"].astype(str))
        beta, _intercept = _fit(X_use[train], y[train], fit_kwargs, warnings, where=f"{drug} {label}")
        stats = source_statistics(X_use[train], y[train], lineage[train], beta, features_use)
        pack = editor_pack(features_use, stats)
        prepared.append(
            {
                "train": train,
                "val": val,
                "beta": beta,
                "pack": pack,
                "X": X_use,
                "features": features_use,
                "block_ids": block_use,
                "protected": protected_use,
                "lineage": lineage,
            }
        )
    # The grid helpers assume one column layout. Score each split's own layout
    # by giving select_family a view whose X is already the split's matrix and
    # whose block ids match. Splits can differ, so the grid is scored per split
    # inside select_family using item["X"] and the shared block_ids argument.
    # Column layouts differ, so the shared-block helper cannot be used.
    return _score_heterogeneous(drug, label, eligible, prepared, y, shared)


def _score_heterogeneous(drug, label, eligible, prepared, y, shared) -> dict:
    """Score a grid when each inner split has its own training vocabulary."""
    config = shared["e3_config"]
    points_out = []
    # Evaluate every grid point on each split, then average.
    from editors.grid import e3_grid as grid_points
    from editors.grid import attenuation_grid, identity_point, propose_r2
    from editors.deterministic import propose_e1, propose_e2

    def family(points, propose):
        per_point = []
        edited_sets = []
        for point in points:
            fold_scores = []
            edited = set()
            for item in prepared:
                proposal = propose(item["pack"], point)
                allowed = COMMON.by_block(item["pack"])
                result = apply_proposal(
                    item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], point, allowed
                )
                probability = _predict_mode(
                    "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], result["beta"], item["beta"], 0.0
                )
                fold_scores.append(float(brier(y[item["val"]], probability)))
                edited |= {
                    str(edit["block_id"])
                    for edit in result.get("accepted", [])
                    if edit.get("scale", 1.0) != 1.0
                }
            per_point.append(
                {
                    "name": point["name"],
                    "mean_brier": float(np.mean(fold_scores)),
                    "fold_brier": fold_scores,
                    "edited_blocks": sorted(edited),
                    "point": point,
                }
            )
            edited_sets.append(edited)
        means = [row["mean_brier"] for row in per_point]
        best = int(np.nanargmin(means))
        return {"selected_index": best, "points": per_point, "edited_sets": edited_sets}

    e3 = family(grid_points(), lambda pack, point: _propose(pack, config, point))
    e1 = family(
        attenuation_grid(),
        lambda pack, point: []
        if point.get("identity")
        else propose_e1(pack, difference_min=shared["e1_difference"], multiplier=point["multiplier"]),
    )
    e2 = family(
        attenuation_grid(),
        lambda pack, point: [] if point.get("identity") else propose_e2(pack, multiplier=point["multiplier"]),
    )
    chosen = e3["points"][e3["selected_index"]]
    # R1 at the selected budget.
    from editors.random_edit import random_edits

    seed_means = []
    for offset in range(200):
        fold_scores = []
        for item, fold_brier_index in zip(prepared, range(len(prepared))):
            # Rebuild the selected edit on this split to match its budget.
            proposal = _propose(item["pack"], config, chosen["point"])
            allowed = COMMON.by_block(item["pack"])
            selected_apply = apply_proposal(
                item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], chosen["point"], allowed
            )
            accepted = [edit for edit in selected_apply.get("accepted", []) if edit.get("scale", 1.0) != 1.0]
            scales = [float(edit["scale"]) for edit in accepted]
            budget = 5 if chosen["point"].get("identity") else int(chosen["point"]["B"])
            kappa = 0.25 if chosen["point"].get("identity") else float(chosen["point"]["kappa"])
            draw = random_edits(
                item["pack"], n_edits=len(scales), scales=scales or [0.5], seed=shared["seed"] + offset, allowed_scales=allowed
            )
            applied = apply_proposal(
                item["beta"],
                item["block_ids"],
                item["protected"],
                draw,
                item["X"][item["train"]],
                {"identity": not draw, "B": budget, "kappa": kappa},
                allowed,
            )
            probability = _predict_mode(
                "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], applied["beta"], item["beta"], 0.0
            )
            fold_scores.append(float(brier(y[item["val"]], probability)))
        seed_means.append(float(np.mean(fold_scores)))
    per_target = []
    for item in prepared:
        names = sorted(set(item["lineage"][item["val"]].tolist()))
        proposal = _propose(item["pack"], config, chosen["point"])
        allowed = COMMON.by_block(item["pack"])
        applied = apply_proposal(
            item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], chosen["point"], allowed
        )
        base = _predict_mode(
            "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], item["beta"], item["beta"], 0.0
        )
        edited_p = _predict_mode(
            "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], applied["beta"], item["beta"], 0.0
        )
        carries = item["X"][item["val"]][:, item["features"]["protected"].to_numpy(dtype=bool)].sum(axis=1) > 0
        pack_by = {row["block_id"]: row for row in item["pack"]}
        oracles = {}
        for space_name, space in (("common", COMMON), ("stage2_group45_only", LEGACY)):
            block_scales = space.by_block(item["pack"])
            oracles[space_name] = []
            for kappa in (0.1, 0.25, 0.5):
                path = oracle_path(
                    item["X"][item["train"]],
                    y[item["train"]],
                    item["X"][item["val"]],
                    y[item["val"]],
                    item["beta"],
                    item["block_ids"],
                    item["protected"],
                    kappa=kappa,
                    max_edits=20,
                    block_scales=block_scales,
                )
                oracles[space_name].append(
                    {
                        "kappa": kappa,
                        "at_budget": path["at_budget"],
                        "n_steps": len(path["steps"]) - 1,
                        "steps": [
                            _annotate(step, pack_by, item["features"], item["beta"]) for step in path["steps"]
                        ],
                    }
                )
        beam = beam_oracle(
            item["X"][item["train"]],
            y[item["train"]],
            item["X"][item["val"]],
            y[item["val"]],
            item["beta"],
            item["block_ids"],
            item["protected"],
            kappa=0.5,
            max_edits=5,
            beam_width=50,
            block_scales=COMMON.by_block(item["pack"]),
        )
        shrink = [
            _uniform(item["beta"], item["block_ids"], item["pack"], item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], y[item["val"]], scale)
            for scale in (0.75, 0.5)
        ]
        # E4 is the strongest legal attenuation of the selected blocks. E5 drops them.
        selected_blocks = sorted(
            {
                str(edit["block_id"])
                for edit in applied.get("accepted", [])
                if edit.get("scale", 1.0) != 1.0
            }
        )
        e4 = e5 = None
        if selected_blocks:
            from editors.contract import validate_and_apply

            masked = validate_and_apply(
                item["beta"],
                item["block_ids"],
                item["protected"],
                [
                    {"block_id": block, "scale": min(allowed.get(block, (0.0,))), "points": 1.0}
                    for block in selected_blocks
                ],
                item["X"][item["train"]],
                budget_b=max(len(selected_blocks), 1),
                kappa=1.0 if chosen["point"].get("identity") else float(chosen["point"]["kappa"]),
                allowed_scales=allowed,
            )
            e4_p = _predict_mode(
                "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], masked["beta"], item["beta"], 0.0
            )
            keep = np.array([block not in set(selected_blocks) for block in item["block_ids"]])
            if keep.any() and len(np.unique(y[item["train"]])) > 1:
                beta_refit, intercept_refit = fit_logistic(item["X"][item["train"]][:, keep], y[item["train"]], **shared["fit_kwargs"])
                full = np.zeros_like(item["beta"])
                full[np.flatnonzero(keep)] = beta_refit
                e5_p = sigmoid(intercept_refit + item["X"][item["val"]] @ full)
            else:
                e5_p = base
        else:
            e4_p = base
            e5_p = base
        decision = item["X"][item["val"]] @ item["beta"]
        # Platt is fit inside the split on the training decision. It is descriptive here.
        train_decision = item["X"][item["train"]] @ item["beta"]
        slope_intercept = fit_platt(train_decision, y[item["train"]])
        c1 = sigmoid(slope_intercept[0] + slope_intercept[1] * decision)
        per_target.append(
            {
                "pseudo_target": names,
                "n": int(len(item["val"])),
                "resistant": int(y[item["val"]].sum()),
                "b0_brier": float(brier(y[item["val"]], base)),
                "e3_brier": float(brier(y[item["val"]], edited_p)),
                "e3_minus_b0_brier": float(brier(y[item["val"]], edited_p) - brier(y[item["val"]], base)),
                "editable_stratum_brier_b0": brier_cells(y[item["val"]], base, carries),
                "uniform_shrink": shrink,
                "oracle": oracles,
                "beam_b_at_most_5_kappa_0_5_common_space": {
                    "best_delta": beam["best_delta"],
                    "delta_by_edits": beam["delta_by_edits"],
                    "beam_width": beam["beam_width"],
                    "label": "sensitivity",
                },
                "murphy": {
                    "B0": murphy(y[item["val"]], base),
                    "E3": murphy(y[item["val"]], edited_p),
                    "E4": murphy(y[item["val"]], e4_p),
                    "E5": murphy(y[item["val"]], e5_p),
                    "C1": murphy(y[item["val"]], c1),
                },
            }
        )
        print(drug, label, names, "B0", per_target[-1]["b0_brier"], "E3", per_target[-1]["e3_brier"], flush=True)
    from editors.grid import pairwise_jaccard

    def compact(result):
        selected = result["points"][result["selected_index"]]
        return {
            "selected": {key: selected["point"].get(key) for key in ("name", "identity", "B", "kappa", "threshold", "multiplier", "group3_threshold", "group3_multiplier")},
            "selected_mean_brier": selected["mean_brier"],
            "selected_edited_blocks": selected["edited_blocks"],
            "identity_mean_brier": next(row["mean_brier"] for row in result["points"] if row["point"].get("identity")),
            "n_points": len(result["points"]),
            "jaccard": pairwise_jaccard(result["edited_sets"]),
            "point_mean_briers": [
                {"name": row["name"], "mean_brier": row["mean_brier"], "n_edited": len(row["edited_blocks"])}
                for row in result["points"]
            ],
        }

    identity_brier = next(row["mean_brier"] for row in e3["points"] if row["point"].get("identity"))
    e4_mean = float(np.mean([item["murphy"]["E4"]["brier"] for item in per_target]))
    e5_mean = float(np.mean([item["murphy"]["E5"]["brier"] for item in per_target]))
    return {
        "label": label,
        "eligible_lineages": eligible,
        "E3": compact(e3),
        "E1": compact(e1),
        "E2": compact(e2),
        "E4_mean_brier": e4_mean,
        "E5_mean_brier": e5_mean,
        "E4_selected": "mask_or_refit" if e4_mean < identity_brier - 1e-15 else "identity",
        "E5_selected": "mask_or_refit" if e5_mean < identity_brier - 1e-15 else "identity",
        "R1": {
            "seeds": 200,
            "mean_brier": float(np.mean(seed_means)),
            "sd_brier": float(np.std(seed_means, ddof=1)),
            "min_brier": float(np.min(seed_means)),
            "max_brier": float(np.max(seed_means)),
        },
        "e3_rank_among_r1": _rank(chosen["mean_brier"], seed_means),
        "nested_e3": _nested_from_scored(e3, prepared),
        "pseudo_targets": per_target,
        "identity_mean_brier": identity_brier,
    }


def _nested_from_scored(e3_result: dict, prepared: list[dict]) -> list[dict]:
    """Select on the other pseudo-targets' Briers and read the held-out fold's Brier.

    Each fold's model was already trained without that fold, so this is the nest.
    """
    out = []
    n_folds = len(prepared)
    for hold, item in enumerate(prepared):
        best = None
        for row in e3_result["points"]:
            scores = [row["fold_brier"][index] for index in range(n_folds) if index != hold]
            mean = float(np.mean(scores)) if scores else float("nan")
            if best is None or mean < best[0] - 1e-15:
                best = (mean, row)
        row = best[1]
        out.append(
            {
                "scored_on": sorted(set(item["lineage"][item["val"]].tolist())),
                "selected_point": row["name"],
                "selection_mean_brier": best[0],
                "b0_brier": next(
                    identity["fold_brier"][hold]
                    for identity in e3_result["points"]
                    if identity["point"].get("identity")
                ),
                "e3_brier": row["fold_brier"][hold],
                "e3_minus_b0": row["fold_brier"][hold]
                - next(
                    identity["fold_brier"][hold]
                    for identity in e3_result["points"]
                    if identity["point"].get("identity")
                ),
            }
        )
    return out


def _nested_heterogeneous(prepared, y, config) -> list[dict]:
    out = []
    for hold, item in enumerate(prepared):
        others = [other for index, other in enumerate(prepared) if index != hold]
        # Select by the mean of the other splits. Reuse the already-scored path
        # by refitting only the selection, which is the pre-registered nest.
        from editors.grid import e3_grid as grid_points

        best = None
        for point in grid_points():
            scores = []
            for other in others:
                proposal = _propose(other["pack"], config, point)
                allowed = COMMON.by_block(other["pack"])
                applied = apply_proposal(
                    other["beta"], other["block_ids"], other["protected"], proposal, other["X"][other["train"]], point, allowed
                )
                probability = _predict_mode(
                    "source_intercept_mle", other["X"][other["train"]], y[other["train"]], other["X"][other["val"]], applied["beta"], other["beta"], 0.0
                )
                scores.append(float(brier(y[other["val"]], probability)))
            mean = float(np.mean(scores))
            if best is None or mean < best[0] - 1e-15:
                best = (mean, point)
        point = best[1]
        proposal = _propose(item["pack"], config, point)
        allowed = COMMON.by_block(item["pack"])
        applied = apply_proposal(
            item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], point, allowed
        )
        edited = _predict_mode(
            "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], applied["beta"], item["beta"], 0.0
        )
        base = _predict_mode(
            "source_intercept_mle", item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], item["beta"], item["beta"], 0.0
        )
        out.append(
            {
                "scored_on": sorted(set(item["lineage"][item["val"]].tolist())),
                "selected_point": point.get("name"),
                "b0_brier": float(brier(y[item["val"]], base)),
                "e3_brier": float(brier(y[item["val"]], edited)),
                "e3_minus_b0": float(brier(y[item["val"]], edited) - brier(y[item["val"]], base)),
            }
        )
    return out


def prepare_drug(drug: str, held_out: str, study: dict) -> dict:
    source = load_source(drug, held_out)
    if (source["LINEAGE_CODE"] == held_out).any():
        raise RuntimeError(f"fold_{held_out} source contains its held-out lineage.")
    genes = [item["gene"] for item in study["loci"][drug]]
    mutations = _mutations(genes, set(source["UNIQUEID"].astype(str)))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    loci = loci_from_config(study)
    distances = rpoB_ligand_distances(RAW / "cryptic" / "NC_000962.3.fasta", RAW / "pdb" / "5uhc.cif") if drug == "RIF" else None
    built = build_matrix(
        mutations,
        source,
        drug=drug,
        grades=_grades(drug),
        gene_classes=gene_classes,
        pocket_distance=distances,
        af_threshold=0.75,
        min_carriers=int(study["features"]["min_carriers"]),
        linkage_r=float(study["features"]["linkage_abs_r"]),
        genes=genes,
        loci=loci,
        genome=genome,
        collision_index=_collision_index(),
    )
    features = built["features"].reset_index(drop=True)
    return {
        "source_rows": int(len(source)),
        "source_lineages": sorted(set(source["LINEAGE_CODE"].astype(str))),
        "gap": _gap(built),
        "collision_log_rows": len(built.get("collision_log", [])),
        "n_features": int(features.shape[0]),
        "n_protected_features": int(features["protected"].sum()),
        "source": source,
        "lineage": built["lineage"],
        "y": built["y"],
        "built": built,
        "features": features,
        "block_ids": features["block_id"].astype(str).tolist(),
        "protected": set(features.loc[features["protected"].astype(bool), "block_id"].astype(str)),
        "X": built["X"],
        "fit_kwargs": {
            "C": 1.0,
            "l1_ratio": 0.5,
            "max_iter": int(study["model"]["max_iter"]),
            "tol": float(study["model"]["tol"]),
            "seed": int(study["model"]["seed"]),
        },
        "warnings": [],
        "min_carriers": int(study["features"]["min_carriers"]),
        "e3_config": study["editor"]["e3"],
        "e1_difference": float(study["editor"]["e1_lineage_difference_min"]),
        "seed": int(study["model"]["seed"]),
    }


def main() -> None:
    study = study_config()
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "label": "DEV-ONLY",
        "held_out": "L4",
        "drugs": {},
    }
    for drug, primary, sensitivity in (
        ("RIF", ["L2", "L3"], ["L1", "L2", "L3"]),
        ("INH", ["L1", "L2", "L3"], None),
    ):
        print("prepare", drug, flush=True)
        shared = prepare_drug(drug, "L4", study)
        drug_report = {
            "source_rows": shared["source_rows"],
            "source_lineages": shared["source_lineages"],
            "gap_af_0.75": shared["gap"],
            "n_features": shared["n_features"],
            "n_protected_features": shared["n_protected_features"],
            "collision_log_rows": shared["collision_log_rows"],
            "primary": score_fold(drug, "L4", primary, "primary", shared),
        }
        if sensitivity is not None:
            drug_report["sensitivity_l1_inclusive"] = score_fold(drug, "L4", sensitivity, "sensitivity_l1_inclusive", shared)
            drug_report["sensitivity_5snp_lineage_set"] = (
                "On this source the lineages with at least 100 resistant 5-SNP blocks are L1, L2 and L3, "
                "the same set as the L1-inclusive sensitivity. The grid was not scored a second time."
            )
        drug_report["convergence_warnings"] = shared["warnings"]
        # Drop non-JSON objects before serialising.
        report["drugs"][drug] = {key: value for key, value in drug_report.items()}
        print(drug, "primary E3", drug_report["primary"]["E3"]["selected"], flush=True)
    path = ROOT / "outputs" / "stage3" / "pilot_fold_L4.json"
    path.write_text(json.dumps(_jsonable(report), indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
