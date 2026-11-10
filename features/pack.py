"""Knowledge-pack rows. Lineage names are replaced by stratum codes."""

from __future__ import annotations

import numpy as np
import pandas as pd

from core.hashing import sha256_json
from features.whitelist import assert_names_allowed, pack_key_names


def stratum_codes(lineages: np.ndarray) -> dict[str, str]:
    ordered = sorted(set(lineages.tolist()))
    return {lineage: f"S{index}" for index, lineage in enumerate(ordered, start=1)}


def source_statistics(
    matrix: np.ndarray,
    y: np.ndarray,
    lineages: np.ndarray,
    beta: np.ndarray,
    features: pd.DataFrame,
) -> pd.DataFrame:
    codes = stratum_codes(lineages)
    rows = []
    for index, feature in features.iterrows():
        column = matrix[:, index]
        carriers = column > 0
        n_carriers = int(carriers.sum())
        resistant = int(y[carriers].sum()) if n_carriers else 0
        fractions = {}
        for lineage, code in codes.items():
            in_lineage = lineages == lineage
            denom = int((in_lineage & carriers).sum()) if False else int(in_lineage.sum())
            # Carrier fraction within the stratum, not a target-lineage frequency.
            fractions[code] = None if denom == 0 else float(column[in_lineage].mean())
        rows.append(
            {
                "feature_id": feature["feature_id"],
                "block_id": feature["block_id"],
                "beta": float(beta[index]),
                "carriers": n_carriers,
                "carrier_resistant": resistant,
                "carrier_susceptible": n_carriers - resistant,
                "stratum_carrier_fraction": fractions,
            }
        )
    return pd.DataFrame(rows)


def editor_pack(features: pd.DataFrame, stats: pd.DataFrame, *, grade_column: str = "grade_after_rules") -> list[dict]:
    """One row per linkage block. No isolate ids and no lineage names."""
    # Carrier counts come from the source-statistic table. The feature table
    # may carry its own copy; keeping both makes the merge ambiguous.
    left = features.drop(columns=["carriers"], errors="ignore")
    merged = left.merge(stats, on=["feature_id", "block_id"], how="left")
    packs = []
    for block_id, part in merged.groupby("block_id", sort=True):
        protected = bool(part["protected"].any())
        grades = sorted(set(part[grade_column].astype(str)))
        packs.append(
            {
                "block_id": block_id,
                "protected": protected,
                "grade_after_rules": grades,
                "consequences": sorted(set(part["consequence"].astype(str))),
                "gene_classes": sorted(set(part["gene_class"].astype(str))),
                "genes": sorted(set(part["gene"].dropna().astype(str))),
                "feature_ids": sorted(part["feature_id"].astype(str)),
                "evidence_ids": [f"grade:{grade}" for grade in grades],
                "beta_sum": float(part["beta"].sum()),
                "carriers": int(part["carriers"].sum()),
                "carrier_resistant": int(part["carrier_resistant"].sum()),
                "carrier_susceptible": int(part["carrier_susceptible"].sum()),
                "stratum_carrier_fraction": part["stratum_carrier_fraction"].iloc[0],
                "blosum62_min": None
                if part["blosum62"].dropna().empty
                else float(part["blosum62"].min()),
                "rrdr_codon_distance_min": None
                if part["rrdr_codon_distance"].dropna().empty
                else int(part["rrdr_codon_distance"].min()),
                "pocket_distance_angstrom_min": None
                if part["pocket_distance_angstrom"].dropna().empty
                else float(part["pocket_distance_angstrom"].min()),
            }
        )
    assert_names_allowed(pack_key_names(packs), where="editor pack")
    return packs


def pack_hash(rows: list[dict]) -> str:
    return sha256_json(rows)
