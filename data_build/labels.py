"""Section 4.2 label builder and the pre-dedup Role 1 check."""

from __future__ import annotations

import pandas as pd

from data_build.mic import ecoff_call

LINEAGE_MAP = {
    "lineage1": "L1",
    "lineage2": "L2",
    "lineage3": "L3",
    "lineage4": "L4",
}


def _as_frame(frame: pd.DataFrame) -> pd.DataFrame:
    if "UNIQUEID" not in frame.columns:
        frame = frame.reset_index()
    return frame


def role1_pre_dedup_counts(
    phenotypes: pd.DataFrame,
    plates: pd.DataFrame,
    genomes: pd.DataFrame,
    drug: str,
) -> dict[str, dict[str, int]]:
    """Reproduce the attached pre-dedup filter, without the v2 ECOFF re-check.

    Filters, as stated for the attached table: day-14 read, PHENOTYPE_QUALITY
    HIGH, BINARY_PHENOTYPE in {R, S}, TRUST_PHENOTYPES true,
    DUPLICATED_IMAGE false, LINEAGE in L1–L4.
    """
    phenotypes = _as_frame(phenotypes)
    plates = _as_frame(plates)
    genomes = _as_frame(genomes)
    rows = phenotypes[
        (phenotypes["DRUG"] == drug) & (phenotypes["READINGDAY"] == 14)
    ].copy()
    plate_cols = plates.loc[
        plates["READINGDAY"] == 14,
        ["UNIQUEID", "TRUST_PHENOTYPES", "DUPLICATED_IMAGE", "SUBJID", "SITEID", "ISOLATENO"],
    ]
    rows = rows.merge(plate_cols, on="UNIQUEID", how="inner", suffixes=("", "_plate"))
    rows = rows[
        (rows["PHENOTYPE_QUALITY"] == "HIGH")
        & (rows["BINARY_PHENOTYPE"].isin(["R", "S"]))
        & (rows["TRUST_PHENOTYPES"] == True)  # noqa: E712
        & (rows["DUPLICATED_IMAGE"] == False)  # noqa: E712
    ]
    rows = rows.merge(
        genomes[["UNIQUEID", "LINEAGE", "N_LINEAGES", "SPECIES"]],
        on="UNIQUEID",
        how="inner",
    )
    rows = rows[rows["LINEAGE"].isin(LINEAGE_MAP)]
    counts: dict[str, dict[str, int]] = {}
    for lineage, code in LINEAGE_MAP.items():
        part = rows[rows["LINEAGE"] == lineage]
        counts[code] = {
            "R": int((part["BINARY_PHENOTYPE"] == "R").sum()),
            "S": int((part["BINARY_PHENOTYPE"] == "S").sum()),
        }
    return counts


def build_labels(
    phenotypes: pd.DataFrame,
    plates: pd.DataFrame,
    genomes: pd.DataFrame,
    drug: str,
    ecoff: float,
    *,
    plate_designs: tuple[str, ...] | list[str] = ("UKMYC5", "UKMYC6"),
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Apply protocol Section 4.2 and return the labelled rows plus exclusion counts."""
    phenotypes = _as_frame(phenotypes)
    plates = _as_frame(plates)
    genomes = _as_frame(genomes)
    counts: dict[str, int] = {}

    rows = phenotypes[phenotypes["DRUG"] == drug].copy()
    counts["phenotype_rows"] = int(len(rows))

    def drop(mask: pd.Series, reason: str) -> None:
        nonlocal rows
        counts[reason] = int((~mask).sum())
        rows = rows.loc[mask].copy()

    drop(rows["READINGDAY"] == 14, "excluded_not_day14")
    drop(rows["PLATEDESIGN"].isin(list(plate_designs)), "excluded_not_ukmyc")
    drop(rows["PHENOTYPE_QUALITY"] == "HIGH", "excluded_quality_not_high")
    drop(rows["BINARY_PHENOTYPE"].isin(["R", "S"]), "excluded_binary_not_R_or_S")

    plate_cols = [
        "UNIQUEID",
        "READINGDAY",
        "TRUST_PHENOTYPES",
        "DUPLICATED_IMAGE",
        "SUBJID",
        "SITEID",
        "ISOLATENO",
        "PLATEDESIGN",
    ]
    plate_day = plates.loc[plates["READINGDAY"] == 14, plate_cols]
    before = len(rows)
    rows = rows.merge(plate_day, on="UNIQUEID", how="left", suffixes=("", "_plate"))
    matched = rows["TRUST_PHENOTYPES"].notna()
    counts["excluded_no_matching_day14_plate"] = int((~matched).sum())
    counts["phenotype_rows_before_plate_join"] = before
    rows = rows.loc[matched].copy()

    drop(rows["TRUST_PHENOTYPES"] == True, "excluded_untrusted")  # noqa: E712
    drop(rows["DUPLICATED_IMAGE"] == False, "excluded_duplicated_image")  # noqa: E712

    genome_cols = ["UNIQUEID", "SPECIES", "N_LINEAGES", "LINEAGE", "SUBLINEAGE"]
    before = len(rows)
    rows = rows.merge(genomes[genome_cols], on="UNIQUEID", how="left")
    counts["excluded_no_genome"] = int(rows["LINEAGE"].isna().sum())
    rows = rows.loc[rows["LINEAGE"].notna()].copy()

    drop(rows["SPECIES"] == "M. tuberculosis", "excluded_not_m_tuberculosis")
    drop(rows["N_LINEAGES"].fillna(0).astype(int) < 2, "excluded_n_lineages_ge_2")
    drop(~rows["LINEAGE"].isin(["mixed"]), "excluded_mixed_lineage_call")
    animal_or_other = ~rows["LINEAGE"].isin(LINEAGE_MAP)
    counts["excluded_not_L1_L4"] = int(animal_or_other.sum())
    rows = rows.loc[~animal_or_other].copy()

    rows["ECOFF_CALL"] = [ecoff_call(value, ecoff) for value in rows["MIC"]]
    counts["excluded_mic_straddle"] = int((rows["ECOFF_CALL"] == "straddle").sum())
    counts["excluded_mic_unparsed"] = int((rows["ECOFF_CALL"] == "unparsed").sum())
    parsed = rows["ECOFF_CALL"].isin(["R", "S"])
    rows = rows.loc[parsed].copy()
    disagree = rows["ECOFF_CALL"] != rows["BINARY_PHENOTYPE"]
    counts["excluded_binary_disagrees_with_ecoff"] = int(disagree.sum())
    rows = rows.loc[~disagree].copy()

    rows = _resolve_multiple_plates(rows, counts)
    rows["LINEAGE_CODE"] = rows["LINEAGE"].map(LINEAGE_MAP)
    rows["DRUG"] = drug
    rows["ECOFF_MG_L"] = ecoff
    counts["labelled_rows"] = int(len(rows))
    keep = [
        "UNIQUEID",
        "DRUG",
        "LINEAGE",
        "LINEAGE_CODE",
        "SUBLINEAGE",
        "SPECIES",
        "N_LINEAGES",
        "SITEID",
        "SUBJID",
        "ISOLATENO",
        "PLATEDESIGN",
        "READINGDAY",
        "MIC",
        "BINARY_PHENOTYPE",
        "ECOFF_CALL",
        "ECOFF_MG_L",
        "PHENOTYPE_QUALITY",
    ]
    return rows[keep].reset_index(drop=True), counts


def _resolve_multiple_plates(rows: pd.DataFrame, counts: dict[str, int]) -> pd.DataFrame:
    """Keep the earliest day-14 plate per isolate. Discordant plates are excluded.

    In v3.4.1 the phenotype table has one row per UNIQUEID and drug, so this
    step usually removes nothing. The rule is still applied.
    """
    rows = rows.copy()
    rows["_iso"] = pd.to_numeric(rows["ISOLATENO"], errors="coerce")
    grouped = rows.groupby(["UNIQUEID", "DRUG"], dropna=False)
    counts["isolates_with_multiple_qualifying_plates"] = int((grouped.size() > 1).sum())
    discordant_ids: set[str] = set()
    for uniqueid, part in grouped:
        if part["BINARY_PHENOTYPE"].nunique() > 1:
            discordant_ids.add(uniqueid[0] if isinstance(uniqueid, tuple) else uniqueid)
    counts["excluded_discordant_plates"] = int(rows["UNIQUEID"].isin(discordant_ids).sum())
    rows = rows.loc[~rows["UNIQUEID"].isin(discordant_ids)].copy()
    rows = rows.sort_values(["UNIQUEID", "READINGDAY", "_iso", "PLATEDESIGN"])
    rows = rows.drop_duplicates(["UNIQUEID", "DRUG"], keep="first")
    return rows.drop(columns=["_iso"])
