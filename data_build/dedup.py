"""Accession and subject de-duplication (protocol Section 4.3, steps 1).

Genomic near-identity blocking is a separate step. Until it has been run,
each kept isolate is its own block and confirmatory eligibility is not claimed.
"""

from __future__ import annotations

import re

import pandas as pd

BIOSAMPLE = re.compile(r"SAMEA\d+")


def _sort_earliest(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out["_iso"] = pd.to_numeric(out["ISOLATENO"], errors="coerce")
    if "first_public" not in out.columns:
        out["first_public"] = pd.NA
    out["_pub"] = out["first_public"].astype("string")
    return out.sort_values(
        ["_iso", "_pub", "UNIQUEID"],
        kind="mergesort",
        na_position="last",
    )


def deduplicate(
    labels: pd.DataFrame,
    wgs: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, dict[str, int]]:
    rows = labels.copy()
    counts = {"rows_before_dedup": int(len(rows))}
    if wgs is not None:
        wgs_frame = wgs.reset_index() if "UNIQUEID" not in wgs.columns else wgs
        keep_cols = [
            column
            for column in ("UNIQUEID", "run_accession", "sample_accession", "first_public")
            if column in wgs_frame.columns
        ]
        rows = rows.merge(wgs_frame[keep_cols], on="UNIQUEID", how="left")
    else:
        rows["run_accession"] = pd.NA
        rows["sample_accession"] = pd.NA
        rows["first_public"] = pd.NA

    rows["biosample_in_uniqueid"] = rows["UNIQUEID"].map(
        lambda value: (BIOSAMPLE.search(str(value)).group(0) if BIOSAMPLE.search(str(value)) else pd.NA)
    )

    def _drop_key(frame: pd.DataFrame, column: str, reason: str) -> pd.DataFrame:
        present = frame[column].notna() & (frame[column].astype("string") != "")
        keyed = frame.loc[present]
        ordered = _sort_earliest(keyed)
        kept_ids = set(ordered.drop_duplicates(column, keep="first")["UNIQUEID"])
        removed = int(present.sum() - len(kept_ids))
        # Rows with a missing key are kept; they are not treated as one group.
        counts[reason] = removed
        return pd.concat(
            [frame.loc[~present], frame.loc[present & frame["UNIQUEID"].isin(kept_ids)]],
            ignore_index=True,
        )

    rows = _drop_key(rows, "run_accession", "removed_duplicate_run_accession")
    rows = _drop_key(rows, "sample_accession", "removed_duplicate_sample_accession")
    rows = _drop_key(rows, "biosample_in_uniqueid", "removed_duplicate_biosample_in_uniqueid")

    rows["_pair"] = rows["SITEID"].astype("string") + "||" + rows["SUBJID"].astype("string")
    # A missing subject id is not one shared patient. Those rows stay separate.
    missing_subject = rows["SUBJID"].isna() | rows["SUBJID"].astype("string").str.strip().isin(["", "<NA>", "None", "nan"])
    rows.loc[missing_subject, "_pair"] = "missing_subject:" + rows.loc[missing_subject, "UNIQUEID"].astype(str)
    pair_n = rows.groupby("_pair")["BINARY_PHENOTYPE"].nunique()
    discordant_pairs = set(pair_n[pair_n > 1].index)
    counts["subject_pairs"] = int(rows["_pair"].nunique())
    counts["subject_pairs_with_discordant_phenotype"] = int(len(discordant_pairs))
    ordered = _sort_earliest(rows)
    kept = ordered.drop_duplicates("_pair", keep="first").copy()
    counts["removed_duplicate_subject"] = int(len(rows) - len(kept))
    counts["rows_after_subject_dedup"] = int(len(kept))
    # Singleton blocks until VCF distances exist. Not a near-clone cluster.
    kept["block_id"] = "singleton:" + kept["UNIQUEID"].astype(str)
    kept["block_method"] = "singleton_pending_vcf_distance"
    kept = kept.drop(columns=["_pair"])
    return kept.reset_index(drop=True), counts


def resistant_counts(labels: pd.DataFrame) -> dict[str, int]:
    resistant = labels[labels["BINARY_PHENOTYPE"] == "R"]
    return {
        str(lineage): int(count)
        for lineage, count in resistant.groupby("LINEAGE_CODE").size().items()
    }
