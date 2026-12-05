#!/usr/bin/env python3
"""Plot Study D confirmatory mean Brier versus k from studyd_results.json only."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "evidence" / "studyd_results.json"
OUT = Path(__file__).resolve().parent / "brier_vs_k.pdf"
OUT_PNG = Path(__file__).resolve().parent / "brier_vs_k.png"

ORDER_A = [
    "editor",
    "museamr_frozen_head",
    "retrain_source_plus_k",
    "platt_k",
    "importance_reweight",
    "isotonic_k",
    "identity",
]
ORDER_B = ["editor", "E2", "E1", "E5", "E3", "E4", "identity"]

LABELS = {
    "editor": "LLM editor",
    "museamr_frozen_head": "Frozen-head intercept refit",
    "retrain_source_plus_k": "Retrain on source plus $k$",
    "platt_k": "Platt scaling on $k$",
    "importance_reweight": "Importance reweighting",
    "isotonic_k": "Isotonic recalibration on $k$",
    "identity": "Identity (no $k$ labels)",
    "E1": "E1",
    "E2": "E2",
    "E3": "E3",
    "E4": "E4",
    "E5": "E5",
}

# Colour-blind safer pairs; editor is black and slightly thicker in both panels.
COLORS = {
    "editor": "#111111",
    "museamr_frozen_head": "#0072B2",
    "retrain_source_plus_k": "#009E73",
    "platt_k": "#E69F00",
    "importance_reweight": "#56B4E9",
    "isotonic_k": "#D55E00",
    "identity": "#999999",
    "E1": "#CC79A7",
    "E2": "#0072B2",
    "E3": "#009E73",
    "E4": "#E69F00",
    "E5": "#56B4E9",
}
MARKERS = {
    "editor": "o",
    "museamr_frozen_head": "s",
    "retrain_source_plus_k": "D",
    "platt_k": "^",
    "importance_reweight": "v",
    "isotonic_k": "P",
    "identity": "x",
    "E1": "^",
    "E2": "s",
    "E3": "D",
    "E4": "v",
    "E5": "P",
}


def load():
    data = json.loads(SRC.read_text())
    assert data["sealed_files_opened"] is False
    by_k = data["by_k"]
    ks = [10, 25, 50, 100]
    series = {}
    methods = set()
    for k in ks:
        block = by_k[str(k)]["mean_brier"]
        methods.update(block)
        for method, val in block.items():
            series.setdefault(method, {"k": [], "mean": [], "lo": [], "hi": []})
            series[method]["k"].append(k)
            series[method]["mean"].append(val["mean"])
            series[method]["lo"].append(val["ci95"][0])
            series[method]["hi"].append(val["ci95"][1])
    return series, data


def draw_panel(ax, series, methods, ylabel=True):
    for method in methods:
        s = series[method]
        yerr = [
            [m - lo for m, lo in zip(s["mean"], s["lo"])],
            [hi - m for m, hi in zip(s["mean"], s["hi"])],
        ]
        lw = 2.0 if method == "editor" else 1.3
        z = 3 if method == "editor" else 2
        ax.errorbar(
            s["k"],
            s["mean"],
            yerr=yerr,
            label=LABELS[method],
            color=COLORS[method],
            marker=MARKERS[method],
            markersize=5.5,
            linewidth=lw,
            capsize=2.5,
            elinewidth=1.0,
            zorder=z,
        )
    ax.set_xticks([10, 25, 50, 100])
    ax.set_xlabel(r"Number of target-lineage labels, $k$")
    if ylabel:
        ax.set_ylabel("Mean Brier score")
    ax.yaxis.set_minor_locator(MultipleLocator(0.002))
    ax.grid(True, which="major", linestyle=":", linewidth=0.6, alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main():
    series, data = load()
    # warm_start is omitted from the axes because it sits far above the others
    # (means 0.1686, 0.1504, 0.1330, 0.1166). It is tabulated in the paper.
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.4), sharex=True)
    draw_panel(axes[0], series, ORDER_A, ylabel=True)
    draw_panel(axes[1], series, ORDER_B, ylabel=False)
    axes[0].set_title("A. Editor and equal-label statistical adapters")
    axes[1].set_title("B. Editor and deterministic editors E1 to E5")
    axes[0].set_ylim(0.090, 0.125)
    axes[1].set_ylim(0.090, 0.105)
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper right")
    axes[1].legend(frameon=False, fontsize=7.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT, dpi=300, bbox_inches="tight")
    fig.savefig(OUT_PNG, dpi=200, bbox_inches="tight")
    print("wrote", OUT)
    print("wrote", OUT_PNG)
    print("drug", data["drug"], "sealed", data["sealed_files_opened"])


if __name__ == "__main__":
    main()
