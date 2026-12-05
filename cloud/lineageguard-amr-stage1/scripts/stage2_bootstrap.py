"""Block bootstrap and site-excluded descriptives on the fold_L4 source.

Does not open a sealed file. L4 phenotypes are not read.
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
from editors.deterministic import propose_e3  # noqa: E402
from editors.grid import apply_proposal  # noqa: E402
from editors.llm_editor import render_prompt  # noqa: E402
from eval.metrics import brier  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from features.structure import rpoB_ligand_distances  # noqa: E402
from features.who_map import load_genome, loci_from_config  # noqa: E402
from models.splits import inner_splits  # noqa: E402
from pilot.diagnostics import oracle_path  # noqa: E402
from postprocess.intercept import fit_platt, refit_intercept, sigmoid  # noqa: E402
from scripts.stage2_pilot import _fit, _grades, _mutations, _predict_mode  # noqa: E402

REPLICATES = 2000


def _groups(block_ids: list[str]) -> dict[str, np.ndarray]:
    groups: dict[str, list[int]] = {}
    for index, block in enumerate(block_ids):
        groups.setdefault(block, []).append(index)
    return {key: np.asarray(value, dtype=int) for key, value in groups.items()}


def _replay(beta: np.ndarray, groups: dict[str, np.ndarray], steps: list[dict]) -> np.ndarray:
    trial = np.array(beta, dtype=float, copy=True)
    for step in steps[1:]:
        trial[groups[step["block"]]] = float(step["scale"]) * beta[groups[step["block"]]]
    return trial


def _bootstrap(y: np.ndarray, left: np.ndarray, right: np.ndarray, blocks: np.ndarray, seed: int) -> dict:
    """Paired resample of blocks. The statistic is Brier(left) - Brier(right)."""
    rng = np.random.default_rng(seed)
    order: dict[str, list[int]] = {}
    for index, block in enumerate(blocks.tolist()):
        order.setdefault(str(block), []).append(index)
    keys = list(order)
    point = float(brier(y, left) - brier(y, right))
    draws = np.empty(REPLICATES, dtype=float)
    for draw in range(REPLICATES):
        chosen = rng.integers(0, len(keys), size=len(keys))
        rows = [index for choice in chosen for index in order[keys[int(choice)]]]
        idx = np.asarray(rows, dtype=int)
        draws[draw] = brier(y[idx], left[idx]) - brier(y[idx], right[idx])
    return {
        "point": point,
        "se": float(draws.std(ddof=1)),
        "replicates": REPLICATES,
    }


def _dominant_site(source: pd.DataFrame, ids: list[str], y: np.ndarray, val: np.ndarray) -> dict:
    part = source.set_index("UNIQUEID").loc[ids]
    sites = part["SITEID"].astype(str).to_numpy()[val]
    outcomes = y[val]
    resistant = sites[outcomes == 1]
    counts = pd.Series(resistant).value_counts()
    site = str(counts.index[0])
    return {"site": site, "resistant_at_site": int(counts.iloc[0]), "resistant": int(len(resistant)), "keep": sites != site}


def main() -> None:
    study = study_config()
    pilot = json.loads((ROOT / "outputs" / "stage2" / "pilot_fold_L4.json").read_text(encoding="utf-8"))
    blocks = pd.read_csv(ROOT / "outputs" / "stage2" / "blocks_marin_rlc_plus_drug_loci.tsv", sep="\t")
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    loci = loci_from_config(study)
    distances = rpoB_ligand_distances(RAW / "cryptic" / "NC_000962.3.fasta", RAW / "pdb" / "5uhc.cif")
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    prompt_template = (ROOT / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    fit_kwargs = {
        "C": 1.0,
        "l1_ratio": 0.5,
        "max_iter": int(study["model"]["max_iter"]),
        "tol": float(study["model"]["tol"]),
        "seed": int(study["model"]["seed"]),
    }
    report = {"stamps": now_stamps(), "sealed_files_opened": False, "replicates": REPLICATES, "drugs": {}}
    for drug in ("RIF", "INH"):
        print(drug, flush=True)
        source = load_source(drug, "L4")
        genes = [item["gene"] for item in study["loci"][drug]]
        mutations = _mutations(genes, set(source["UNIQUEID"].astype(str)))
        built = build_matrix(
            mutations,
            source,
            drug=drug,
            grades=_grades(drug),
            gene_classes=gene_classes,
            pocket_distance=distances if drug == "RIF" else None,
            af_threshold=0.75,
            min_carriers=int(study["features"]["min_carriers"]),
            linkage_r=float(study["features"]["linkage_abs_r"]),
            genes=genes,
            loci=loci,
            genome=genome,
        )
        X, y, lineage = built["X"], built["y"], built["lineage"]
        features = built["features"].reset_index(drop=True)
        block_ids = features["block_id"].astype(str).tolist()
        protected = set(features.loc[features["protected"].astype(bool), "block_id"].astype(str))
        selected = pilot["drugs"][drug]["grids"]["E3"]["selected"]
        splits = inner_splits(lineage, y, built["sample_block"], min_resistant=100)
        accessions = source.set_index("UNIQUEID").loc[built["sample_ids"], "run_accession"].astype(str)
        snp = accessions.map(blocks.set_index("accession")["block_12"]).to_numpy()
        sub = source.set_index("UNIQUEID").loc[built["sample_ids"], "SUBLINEAGE"].astype(str).to_numpy()
        per_target = []
        warnings: list[dict] = []
        decision = np.full(len(y), np.nan)
        prepared = []
        for train, val in splits:
            beta, _ = _fit(X[train], y[train], fit_kwargs, warnings, where=f"{drug} bootstrap")
            decision[val] = X[val] @ beta
            stats = source_statistics(X[train], y[train], lineage[train], beta, features)
            pack = editor_pack(features, stats)
            if selected.get("identity"):
                edited = beta
            else:
                proposal = propose_e3(
                    pack, study["editor"]["e3"], threshold=selected["threshold"], multiplier=selected["multiplier"]
                )
                edited = apply_proposal(beta, block_ids, protected, proposal, X[train], selected)["beta"]
            original_intercept = refit_intercept(X[train] @ beta, y[train])
            p0 = _predict_mode("source_intercept_mle", X[train], y[train], X[val], beta, beta, original_intercept)
            p3 = _predict_mode("source_intercept_mle", X[train], y[train], X[val], edited, beta, original_intercept)
            path = oracle_path(
                X[train], y[train], X[val], y[val], beta, block_ids, protected, kappa=0.25, max_edits=20
            )
            oracle_beta = _replay(beta, _groups(block_ids), path["steps"])
            poracle = _predict_mode(
                "source_intercept_mle", X[train], y[train], X[val], oracle_beta, beta, original_intercept
            )
            prepared.append((val, p0, p3, poracle, beta, edited))
        observed = np.isfinite(decision)
        platt_a, platt_b = fit_platt(decision[observed], y[observed])
        prompts = None
        # One full-source pack, for the prompt-size table. Fold_L4 source only.
        beta_full, _ = _fit(X, y, fit_kwargs, warnings, where=f"{drug} prompt")
        full_pack = editor_pack(features, source_statistics(X, y, lineage, beta_full, features))
        text = render_prompt(prompt_template, drug=drug, budget_b=10, kappa=0.25, pack=full_pack)
        prompts = {
            "characters": len(text),
            "blocks": len(full_pack),
            "chunks": {str(size): int(np.ceil(len(full_pack) / size)) for size in (20, 40, 60)},
            "approximate_tokens_chars_over_4": int(np.ceil(len(text) / 4)),
            "tokenizer": "none installed; characters/4, provider tokenizer differs",
        }
        for val, p0, p3, poracle, _beta, _edited in prepared:
            names = sorted(set(lineage[val].tolist()))
            c1 = sigmoid(platt_a + platt_b * decision[val])
            schemes = {
                "singleton": np.array([f"row-{i}" for i in val]),
                "sublineage": sub[val],
                "snp_12_marin_rlc_plus_drug_loci": snp[val],
            }
            boot = {}
            for scheme, labels in schemes.items():
                labels = np.asarray(labels, dtype=object)
                keep = np.array([value == value and value is not None for value in labels])
                boot[scheme] = {
                    "rows": int(keep.sum()),
                    "delta_e3": _bootstrap(y[val][keep], p0[keep], p3[keep], labels[keep], 20261110),
                    "delta_c1": _bootstrap(y[val][keep], p0[keep], c1[keep], labels[keep], 20261111),
                    "h_oracle": _bootstrap(y[val][keep], p0[keep], poracle[keep], labels[keep], 20261112),
                }
            site = _dominant_site(source, built["sample_ids"], y, val)
            keep = site.pop("keep")
            per_target.append(
                {
                    "pseudo_target": names,
                    "bootstrap": boot,
                    "dominant_site_excluded": {
                        **site,
                        "rows_remaining": int(keep.sum()),
                        "b0_brier": float(brier(y[val][keep], p0[keep])) if keep.any() else None,
                        "e3_brier": float(brier(y[val][keep], p3[keep])) if keep.any() else None,
                        "h_e3": float(brier(y[val][keep], p0[keep]) - brier(y[val][keep], p3[keep])) if keep.any() else None,
                        "h_oracle": float(brier(y[val][keep], p0[keep]) - brier(y[val][keep], poracle[keep])) if keep.any() else None,
                    },
                }
            )
        report["drugs"][drug] = {
            "e3_selected": selected,
            "oracle_kappa": 0.25,
            "prompt_fold_L4_source": prompts,
            "pseudo_targets": per_target,
            "convergence_warnings": warnings,
        }
        print(drug, "done", prompts["blocks"], "blocks", flush=True)
    # Call counts are the panel's reading of protocol section 14. They are not prices.
    report["call_counts_panel_reading"] = {
        "note": "Formulas as read by the gap panel from protocol section 14. R=5. Not a price lookup. The '2 extra' noise term is the panel's reading.",
        "F3": {"tier1_L_X1_X4": 90, "tier2_X2_X3_X5_X6_E7": 150, "study_B_Lk": 600, "study_B_noise_panel": 240, "pilot_80v_to_120v": "80v-120v"},
        "F4": {"tier1_L_X1_X4": 120, "tier2_X2_X3_X5_X6_E7": 200, "study_B_Lk": 800, "study_B_noise_panel": 320, "pilot_80v_to_120v": "80v-120v"},
    }
    report["folds_not_rendered"] = (
        "Prompts for fold_L1, fold_L2 and fold_L3 were not rendered. Their source tables contain L4 labels, "
        "and that use is not approved."
    )
    path = ROOT / "outputs" / "stage2" / "bootstrap_fold_L4.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
