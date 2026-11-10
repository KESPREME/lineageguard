"""U3 pilots on the fold_L2 and fold_L3 source sides, then the mechanical veto.

Refuses unless the annotated tag freeze1-rc1 exists and u3.approved is true.
Does not read fold_L1 source labels. Does not open a sealed file. Does not
call a model. Does not change δ.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.config import study_config  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.folds import load_source  # noqa: E402
from eval.headroom import ap4_consequence, family_a_call, h_oracle_max, pooled_room_bound  # noqa: E402
from eval.metrics import brier  # noqa: E402
from scripts.stage2_bootstrap import _bootstrap, _dominant_site, _groups, _replay  # noqa: E402
from scripts.stage2_pilot import _jsonable, _predict_mode  # noqa: E402
from scripts.stage3_pilot import prepare_drug, score_fold  # noqa: E402

BLOCKS = ROOT / "outputs" / "stage2" / "blocks_marin_rlc_plus_drug_loci.tsv"
MIN_RESISTANT_BLOCKS = 100


def gate_errors() -> list[str]:
    errors = []
    tags = subprocess.check_output(["git", "tag", "--list", "freeze1-rc1"], cwd=ROOT, text=True).strip()
    if tags != "freeze1-rc1":
        errors.append("freeze1-rc1 tag is missing")
    decisions = yaml.safe_load((ROOT / "config" / "open_decisions.yaml").read_text(encoding="utf-8"))
    if decisions.get("u3", {}).get("approved") is not True:
        errors.append("u3.approved is not true")
    return errors


def _resistant_blocks(source: pd.DataFrame, blocks: pd.DataFrame) -> dict:
    """Unique resistant 12-SNP blocks per lineage. Missing archive runs are excluded."""
    known = set(blocks["accession"].astype(str))
    merged = source.copy()
    merged["accession"] = merged["run_accession"].astype(str)
    merged = merged.merge(blocks[["accession", "block_12", "block_5"]], on="accession", how="left")
    resistant = merged["BINARY_PHENOTYPE"].astype(str) == "R"
    missing = sorted(set(merged.loc[resistant & ~merged["accession"].isin(known), "accession"]))
    counted = merged[resistant & merged["accession"].isin(known)]
    out = {}
    for lineage, part in counted.groupby(counted["LINEAGE_CODE"].astype(str)):
        out[str(lineage)] = {
            "resistant_isolates_with_a_block": int(len(part)),
            "resistant_12snp_blocks": int(part["block_12"].nunique()),
            "resistant_5snp_blocks": int(part["block_5"].nunique()),
        }
    return {"by_lineage": out, "resistant_accessions_without_a_block": missing}


def _eligible(counts: dict, key: str) -> list[str]:
    return sorted(
        lineage for lineage, row in counts["by_lineage"].items() if row[key] >= MIN_RESISTANT_BLOCKS
    )


def _records_from_counts(primary: dict, fold: str, drug: str, counts: dict) -> list[dict]:
    eligible = set(_eligible(counts, "resistant_12snp_blocks"))
    records = []
    for target in primary["pseudo_targets"]:
        lineage = target["pseudo_target"][0]
        for space in ("common", "stage2_group45_only"):
            h_oracle = h_oracle_max(target["oracle"][space])
            h_e3 = float(target["b0_brier"] - target["e3_brier"])
            records.append(
                {
                    "drug": drug,
                    "fold": fold,
                    "lineage": lineage,
                    "space": space,
                    "eligible": lineage in eligible,
                    "resistant_12snp_blocks": counts["by_lineage"].get(lineage, {}).get("resistant_12snp_blocks"),
                    "h_oracle": h_oracle,
                    "b0_brier": float(target["b0_brier"]),
                    "h_e3": h_e3,
                    "room": h_oracle - h_e3,
                    "n": int(target["n"]),
                }
            )
    return records


def _split_layout(shared: dict, train: np.ndarray, lineage: np.ndarray, y: np.ndarray, where: str):
    """Same training-vocabulary filter as score_fold."""
    from scripts.stage2_pilot import _fit

    X = shared["X"]
    keep_columns = X[train].sum(axis=0) >= int(shared["min_carriers"])
    if not keep_columns.any():
        keep_columns = np.ones(X.shape[1], dtype=bool)
    X_use = X[:, keep_columns]
    features_use = shared["features"].iloc[np.flatnonzero(keep_columns)].reset_index(drop=True)
    beta, _intercept = _fit(X_use[train], y[train], shared["fit_kwargs"], shared["warnings"], where=where)
    pack = _pack_for_layout(shared, X_use, train, lineage, y, beta, features_use)
    return X_use, features_use, beta, pack


def _bootstrap_fold(drug: str, held_out: str, pilot_block: dict, study: dict) -> list[dict]:
    """Replay the stored greedy path on the same training vocabulary. Does not search again."""
    from editors.action_space import ActionSpace
    from editors.grid import apply_proposal
    from scripts.stage3_pilot import _propose

    shared = prepare_drug(drug, held_out, study)
    source = shared["source"].set_index("UNIQUEID")
    built = shared["built"]
    ids = built["sample_ids"]
    accessions = source.loc[ids, "run_accession"].astype(str).to_numpy()
    sub = source.loc[ids, "SUBLINEAGE"].astype(str).to_numpy()
    blocks = pd.read_csv(BLOCKS, sep="\t")
    snp_map = blocks.set_index("accession")["block_12"].astype(str).to_dict()
    snp = np.array([snp_map.get(item, f"missing-{item}") for item in accessions], dtype=object)
    y = shared["y"]
    lineage = shared["lineage"]
    out = []
    for target in pilot_block["pseudo_targets"]:
        name = target["pseudo_target"][0]
        val = np.flatnonzero(lineage == name)
        train = np.flatnonzero(lineage != name)
        X_use, _features, beta, pack = _split_layout(shared, train, lineage, y, f"{drug} {held_out} bootstrap")
        block_ids = _features["block_id"].astype(str).tolist()
        paths = target["oracle"]["common"]
        winning = None
        best_budget = None
        best_gain = None
        for path in paths:
            for budget in ("5", "10", "20"):
                gain = float(path["at_budget"][budget]["delta_brier"])
                if best_gain is None or gain > best_gain:
                    best_gain = gain
                    winning = path
                    best_budget = budget
        kept = [step for step in winning["steps"] if step["edits"] <= int(best_budget)]
        oracle_beta = _replay(beta, _groups(block_ids), kept)
        p0 = _predict_mode("source_intercept_mle", X_use[train], y[train], X_use[val], beta, beta, 0.0)
        point = pilot_block["E3"]["selected"]
        proposal = _propose(pack, shared["e3_config"], point)
        protected = set(_features.loc[_features["protected"].astype(bool), "block_id"].astype(str))
        edited = apply_proposal(
            beta, block_ids, protected, proposal, X_use[train], point, ActionSpace().by_block(pack)
        )["beta"]
        p3 = _predict_mode("source_intercept_mle", X_use[train], y[train], X_use[val], edited, beta, 0.0)
        poracle = _predict_mode("source_intercept_mle", X_use[train], y[train], X_use[val], oracle_beta, beta, 0.0)
        schemes = {
            "singleton": (np.array([f"row-{i}" for i in val]), np.ones(len(val), dtype=bool)),
            "sublineage": (sub[val], np.ones(len(val), dtype=bool)),
            "snp_12": (snp[val], np.ones(len(val), dtype=bool)),
            "snp_12_drop_absent": (snp[val], np.array([not str(label).startswith("missing-") for label in snp[val]])),
        }
        boot = {}
        room_draws = None
        for scheme, (labels, keep) in schemes.items():
            labels = np.asarray(labels)[keep]
            boot[scheme] = {
                "rows": int(keep.sum()),
                "blocks": int(len(set(labels.tolist()))) if keep.any() else 0,
                "delta_e3": _bootstrap(y[val][keep], p0[keep], p3[keep], labels, 20261110) if keep.any() else None,
                "h_oracle": _bootstrap(y[val][keep], p0[keep], poracle[keep], labels, 20261112) if keep.any() else None,
            }
            if scheme == "snp_12" and keep.any():
                # Room = Brier(E3) - Brier(oracle) on the same resample.
                room_draws = _room_draws(y[val][keep], p3[keep], poracle[keep], labels, 20261113)
        site = _dominant_site(shared["source"], ids, y, val)
        keep = site.pop("keep")
        out.append(
            {
                "pseudo_target": [name],
                "oracle_kappa": winning["kappa"],
                "oracle_budget": best_budget,
                "bootstrap": boot,
                "room_snp12_draws_summary": {
                    "point": float(room_draws.mean()) if room_draws is not None else None,
                    "n": int(len(val)),
                },
                "room_draws": room_draws.tolist() if room_draws is not None else [],
                "dominant_site_excluded": {
                    **site,
                    "rows_remaining": int(keep.sum()),
                    "h_e3": float(brier(y[val][keep], p0[keep]) - brier(y[val][keep], p3[keep])) if keep.any() else None,
                    "h_oracle": float(brier(y[val][keep], p0[keep]) - brier(y[val][keep], poracle[keep])) if keep.any() else None,
                },
            }
        )
    return out


def _pack_for_layout(shared, X_use, train, lineage, y, beta, features_use) -> list[dict]:
    from features.pack import editor_pack, source_statistics

    stats = source_statistics(X_use[train], y[train], lineage[train], beta, features_use)
    return editor_pack(features_use, stats)


def _room_draws(y, p_e3, p_oracle, blocks, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    order: dict[str, list[int]] = {}
    for index, block in enumerate(np.asarray(blocks).tolist()):
        order.setdefault(str(block), []).append(index)
    keys = list(order)
    draws = np.empty(2000, dtype=float)
    for draw in range(2000):
        chosen = rng.integers(0, len(keys), size=len(keys))
        rows = [index for choice in chosen for index in order[keys[int(choice)]]]
        idx = np.asarray(rows, dtype=int)
        draws[draw] = brier(y[idx], p_e3[idx]) - brier(y[idx], p_oracle[idx])
    return draws


def _write_veto(records: list[dict], room_by_drug: dict) -> None:
    by_drug: dict[str, list[dict]] = {}
    for row in records:
        by_drug.setdefault(row["drug"], []).append(row)
    drugs = {}
    for drug, rows in by_drug.items():
        common = family_a_call(rows, space="common")
        legacy = family_a_call(rows, space="stage2_group45_only")
        drugs[drug] = {
            "common_space": common,
            "stage2_group45_only_space": legacy,
            "mechanical_call": common,
            "mechanical_space": "common",
            "ap4": ap4_consequence(common),
            "room_pooled_bootstrap": room_by_drug.get(drug, {"status": "not_computed"}),
            "per_target": rows,
        }
    payload = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "label": "DEV-ONLY",
        "rule": "AP-2 median of greedy H_oracle at the max over B and kappa. AP-4 applied to the common-space call.",
        "drugs": drugs,
    }
    path = ROOT / "outputs" / "stage3" / "veto.json"
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(path)


def main() -> None:
    errors = gate_errors()
    if errors:
        print("Refusing U3: " + "; ".join(errors), file=sys.stderr)
        raise SystemExit(2)
    if "L1" in sys.argv:
        print("Refusing: fold_L1 source is not label-used.", file=sys.stderr)
        raise SystemExit(2)
    study = study_config()
    blocks = pd.read_csv(BLOCKS, sep="\t")
    all_records = []
    room_draws: dict[str, list[np.ndarray]] = {}
    room_weights: dict[str, list[float]] = {}
    for held_out in ("L2", "L3"):
        report = {
            "stamps": now_stamps(),
            "sealed_files_opened": False,
            "label": "DEV-ONLY",
            "held_out": held_out,
            "drugs": {},
        }
        for drug in ("RIF", "INH"):
            print("prepare", drug, held_out, flush=True)
            source = load_source(drug, held_out)
            counts = _resistant_blocks(source, blocks)
            eligible = _eligible(counts, "resistant_12snp_blocks")
            print(drug, held_out, "eligible", eligible, counts["by_lineage"], flush=True)
            shared = prepare_drug(drug, held_out, study)
            primary = score_fold(drug, held_out, eligible, "primary", shared)
            report["drugs"][drug] = {
                "source_rows": shared["source_rows"],
                "source_lineages": shared["source_lineages"],
                "resistant_block_counts": counts,
                "n_features": shared["n_features"],
                "n_protected_features": shared["n_protected_features"],
                "collision_log_rows": shared["collision_log_rows"],
                "primary": primary,
                "convergence_warnings": shared["warnings"],
            }
        path = ROOT / "outputs" / "stage3" / f"pilot_fold_{held_out}.json"
        for drug in ("RIF", "INH"):
            boot = _bootstrap_fold(drug, held_out, report["drugs"][drug]["primary"], study)
            for item in boot:
                if item["room_draws"]:
                    room_draws.setdefault(drug, []).append(np.asarray(item["room_draws"], dtype=float))
                    room_weights.setdefault(drug, []).append(float(item["room_snp12_draws_summary"]["n"]))
                item.pop("room_draws", None)
            report["drugs"][drug]["bootstrap"] = boot
            all_records.extend(
                _records_from_counts(
                    report["drugs"][drug]["primary"],
                    f"fold_{held_out}",
                    drug,
                    report["drugs"][drug]["resistant_block_counts"],
                )
            )
        path.write_text(json.dumps(_jsonable(report), indent=2) + "\n", encoding="utf-8")
        print(path, flush=True)
    # fold_L4 was scored before the tag. Its block counts are recomputed. The scores are not.
    l4 = json.loads((ROOT / "outputs" / "stage3" / "pilot_fold_L4.json").read_text(encoding="utf-8"))
    l4_boot = {"stamps": now_stamps(), "sealed_files_opened": False, "drugs": {}}
    for drug in ("RIF", "INH"):
        source = load_source(drug, "L4")
        counts = _resistant_blocks(source, blocks)
        (ROOT / "outputs" / "stage3" / f"block_counts_fold_L4_{drug}.json").write_text(
            json.dumps(counts, indent=2) + "\n", encoding="utf-8"
        )
        all_records.extend(_records_from_counts(l4["drugs"][drug]["primary"], "fold_L4", drug, counts))
        boot = _bootstrap_fold(drug, "L4", l4["drugs"][drug]["primary"], study)
        for item in boot:
            if item["room_draws"]:
                room_draws.setdefault(drug, []).append(np.asarray(item["room_draws"], dtype=float))
                room_weights.setdefault(drug, []).append(float(item["room_snp12_draws_summary"]["n"]))
            item.pop("room_draws", None)
        l4_boot["drugs"][drug] = {"bootstrap": boot, "resistant_block_counts": counts}
    (ROOT / "outputs" / "stage3" / "bootstrap_fold_L4.json").write_text(
        json.dumps(_jsonable(l4_boot), indent=2) + "\n", encoding="utf-8"
    )
    room = {
        drug: pooled_room_bound(room_draws.get(drug, []), room_weights.get(drug, []))
        for drug in ("RIF", "INH")
    }
    _write_veto(all_records, room)


def _json(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    raise TypeError(type(value))


if __name__ == "__main__":
    main()
