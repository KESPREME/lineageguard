"""Deterministic figures. Captions carry the source JSON hash and the DEV-ONLY label."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "outputs" / "stage4" / "studyA_descriptive.json"
OUT = ROOT / "outputs" / "stage4"


def _caption(text: str, digest: str) -> str:
    return f"{text}\nSource SHA-256 {digest}. DEV-ONLY, descriptive."


def main() -> None:
    raw = SRC.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    report = json.loads(raw)
    rows = report["veto_rows_common_eligible"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.4), sharey=False)
    rng = np.random.default_rng(20261111)
    for axis, drug in zip(axes, ("RIF", "INH")):
        subset = [row for row in rows if row["drug"] == drug]
        subset = sorted(subset, key=lambda row: (row["fold"], row["lineage"]))
        ys = [row["h_oracle"] for row in subset]
        xs = np.arange(len(subset)) + rng.uniform(-0.04, 0.04, size=len(subset))
        axis.scatter(xs, ys, color="#1f4e79", zorder=3)
        for index, row in enumerate(subset):
            if drug == "INH" and row["fold"] == "fold_L4" and row["lineage"] == "L1":
                axis.scatter([xs[index]], [ys[index]], color="#b85c38", zorder=4, label="non-confirmatory pseudo-target")
        median = float(np.median(ys))
        axis.axhline(0.005, color="#333333", linestyle="--", linewidth=1, label="δ = 0.005")
        axis.axhline(median, color="#6b8f71", linewidth=1, label=f"median {median:.6f}")
        axis.set_xticks(range(len(subset)))
        axis.set_xticklabels([f"{row['fold'].replace('fold_', '')} {row['lineage']}" for row in subset], rotation=45, ha="right")
        axis.set_title(drug)
        axis.set_ylabel("H_oracle")
        axis.legend(fontsize=7, loc="upper right")
    fig.suptitle(_caption("Greedy H_oracle by pseudo-target, common action space.", digest), fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "h_oracle_dots.png", dpi=120)
    plt.close(fig)

    # Stratum shares, fold_L4 primary targets.
    fold = report["diagnostics_from_committed_pilots"]["fold_L4"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.2), sharey=True)
    order = ["R_protected", "R_not_protected", "S_protected", "S_not_protected"]
    colors = ["#1f4e79", "#b85c38", "#6b8f71", "#c4b48a"]
    for axis, drug in zip(axes, ("RIF", "INH")):
        targets = fold[drug]["pseudo_targets"]
        bottoms = np.zeros(len(targets))
        for key, color in zip(order, colors):
            heights = []
            for target in targets:
                cell = target["editable_stratum_brier_b0"]["cells"][key]
                heights.append(0.0 if cell["share_of_sum"] is None else cell["share_of_sum"])
            axis.bar(range(len(targets)), heights, bottom=bottoms, color=color, label=key)
            bottoms = bottoms + np.asarray(heights)
        axis.set_xticks(range(len(targets)))
        axis.set_xticklabels([target["lineage"] for target in targets])
        axis.set_title(f"fold_L4 {drug}")
        axis.set_ylabel("share of B0 Brier sum")
    axes[0].legend(fontsize=7)
    fig.suptitle(_caption("Editable-stratum Brier shares, protected crossed with R/S.", digest), fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "stratum_shares_fold_L4.png", dpi=120)
    plt.close(fig)
    print(OUT / "h_oracle_dots.png")


if __name__ == "__main__":
    main()
