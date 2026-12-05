"""Beam-50 at κ=0.5 and B≤20. A sensitivity. It cannot change AP-4.

Refuses to run until freeze1-rc2 exists. A timed first target switches the
width to 10 if the projection exceeds 12 CPU-hours per drug. The switch is
logged from process time, before the remaining targets are scored.
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from editors.action_space import ActionSpace  # noqa: E402
from pilot.diagnostics import beam_oracle  # noqa: E402
from scripts.stage3_pilot import prepare_drug  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402

COMMON = ActionSpace()


def _tag() -> None:
    found = subprocess.run(["git", "rev-parse", "freeze1-rc2"], cwd=ROOT, capture_output=True, text=True)
    if found.returncode != 0:
        raise SystemExit("Refusing: freeze1-rc2 does not exist.")


def _eligible(held_out: str, drug: str) -> list[str]:
    from data_build.folds import load_source
    from scripts.stage3_u3 import _resistant_blocks
    import pandas as pd

    source = load_source(drug, held_out)
    table = pd.read_csv(ROOT / "outputs" / "stage2" / "blocks_marin_rlc_plus_drug_loci.tsv", sep="\t", dtype=str)
    counts = _resistant_blocks(source, table)
    return sorted(name for name, row in counts["by_lineage"].items() if int(row["resistant_12snp_blocks"]) >= 100)


def main() -> None:
    _tag()
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    rows = []
    timing = {}
    for drug in ("RIF", "INH"):
        width = 50
        decided = False
        targets = [(fold, name) for fold in ("L2", "L3", "L4") for name in _eligible(fold, drug)]
        for fold, name in targets:
            shared = prepare_drug(drug, fold, study)
            y = shared["y"]
            lineage = shared["lineage"]
            val = np.flatnonzero(lineage == name)
            train = np.flatnonzero(lineage != name)
            X, features, beta, pack = _split_layout(shared, train, lineage, y, f"beam {drug} {fold} {name}")
            block_ids = features["block_id"].astype(str).tolist()
            protected = set(features.loc[features["protected"], "block_id"].astype(str))
            started = time.process_time()
            result = beam_oracle(
                X[train], y[train], X[val], y[val], beta, block_ids, protected,
                kappa=0.5, max_edits=20, beam_width=width, block_scales=COMMON.by_block(pack),
            )
            elapsed = time.process_time() - started
            if not decided:
                projected = elapsed * len(targets) / 3600.0
                timing[drug] = {"seconds_first_target": elapsed, "projected_cpu_hours": projected, "n_targets": len(targets)}
                if projected > 12.0 and width == 50:
                    width = 10
                    timing[drug]["switched_to_beam_width"] = 10
                    result = beam_oracle(
                        X[train], y[train], X[val], y[val], beta, block_ids, protected,
                        kappa=0.5, max_edits=20, beam_width=width, block_scales=COMMON.by_block(pack),
                    )
                decided = True
                print(drug, "beam width", width, "first_s", round(elapsed, 1), flush=True)
            rows.append(
                {
                    "drug": drug,
                    "fold": f"fold_{fold}",
                    "lineage": name,
                    "beam_width": width,
                    "kappa": 0.5,
                    "max_edits": 20,
                    "best_delta": result.get("best_delta"),
                    "label": "sensitivity — cannot change AP-4",
                }
            )
            print(drug, fold, name, result.get("best_delta"), flush=True)
    out = {
        "label": "sensitivity — cannot change AP-4",
        "sealed_files_opened": False,
        "timing": timing,
        "rows": rows,
    }
    path = ROOT / "outputs" / "stage4" / "beam_b20.json"
    path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
