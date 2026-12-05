"""Source-fold feature matrix. Vocabulary and the frequency filter use only
the rows passed in, which must already be a source fold.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
import pandas as pd

from core.errors import SealedPathError
from features.alleles import Locus, cryptic_alleles, inha_upstream_window
from features.blosum62 import blosum62
from features.consequence import _INDEL, consequence, is_confident_call, is_nonsilent, parse_protein
from features.linkage import linkage_blocks
from features.rules import RRDR, grade_after_rules, is_protected_grade

AGGREGATES = (
    "rpoB_RRDR_nonsilent_any",
    "katG_LoF_any",
    "inhA_promoter_any",
    "ahpC_comp_with_katG_G3",
)


def training_column_mask(matrix: np.ndarray, train_rows: np.ndarray, min_carriers: int) -> np.ndarray:
    """Columns with enough carriers in the training rows. Target-only columns drop out."""
    support = matrix[train_rows].sum(axis=0)
    mask = support >= min_carriers
    if not mask.any():
        return np.ones(matrix.shape[1], dtype=bool)
    return mask


def passes_allele_frequency(frs: float, is_null: bool, is_minor: bool, threshold: float) -> bool:
    """Apply the 0.75 rule when FRS is recorded.

    Consensus rows in CRyPTIC v3.4.1 have missing FRS. Those rows are kept
    only when they are not null and not minor. A numeric allele frequency is
    not invented for them.
    """
    if bool(is_null):
        return False
    if frs == frs:  # not NaN
        return float(frs) >= threshold
    return not bool(is_minor)


def _rrdr_distance(amino_acid: int | None) -> int | None:
    if amino_acid is None:
        return None
    if RRDR[0] <= amino_acid <= RRDR[1]:
        return 0
    return min(abs(amino_acid - RRDR[0]), abs(amino_acid - RRDR[1]))


def build_matrix(
    mutations: pd.DataFrame,
    cohort: pd.DataFrame,
    *,
    drug: str,
    grades: dict[tuple[str, str, str], dict],
    gene_classes: dict[str, str],
    pocket_distance: dict[int, float] | None = None,
    af_threshold: float = 0.75,
    min_carriers: int = 5,
    linkage_r: float = 0.9,
    genes: list[str] | None = None,
    loci: dict[str, Locus] | None = None,
    genome: str = "",
    collision_index: dict | None = None,
    carrier_rows: np.ndarray | None = None,
) -> dict:
    if "SEALED" in cohort.columns and bool(cohort["SEALED"].fillna(False).any()):
        raise SealedPathError("Feature matrix refused rows marked SEALED.")
    cohort = cohort.reset_index(drop=True)
    sample_ids = cohort["UNIQUEID"].astype(str).tolist()
    sample_index = {sample: i for i, sample in enumerate(sample_ids)}
    y = (cohort["BINARY_PHENOTYPE"].to_numpy() == "R").astype(np.int8)
    blocks = cohort["block_id"].astype(str).to_numpy()
    lineages = cohort["LINEAGE_CODE"].astype(str).to_numpy()

    mut = mutations.reset_index() if "UNIQUEID" not in mutations.columns else mutations.copy()
    if genes is not None:
        mut = mut[mut["GENE"].isin(genes)]
    mut = mut[mut["UNIQUEID"].astype(str).isin(sample_index)]

    # per-sample calls
    present: dict[str, set[int]] = defaultdict(set)
    ambiguous_gene: dict[str, set[int]] = defaultdict(set)
    meta: dict[str, dict] = {}
    katg_g3: set[int] = set()
    ahpc_promoter: set[int] = set()
    rrdr: set[int] = set()
    katg_lof: set[int] = set()
    inha_promoter: set[int] = set()
    collision_log: list[dict] = []

    for record in mut.itertuples(index=False):
        sample = str(record.UNIQUEID)
        row = sample_index.get(sample)
        if row is None:
            continue
        gene = str(record.GENE)
        mutation = str(record.MUTATION)
        if not is_confident_call(mutation):
            ambiguous_gene[gene].add(row)
            continue
        frs = float(record.FRS) if pd.notna(record.FRS) else float("nan")
        if not passes_allele_frequency(frs, bool(record.IS_NULL), bool(record.IS_MINOR), af_threshold):
            continue
        feature_mutation = mutation
        collision_grade = None
        collision_rule = None
        if collision_index and loci is not None:
            from features.collisions import resolve_collision

            alleles = cryptic_alleles(
                genome,
                loci,
                gene=gene,
                mutation=mutation,
                ref=None if pd.isna(getattr(record, "REF", None)) else str(record.REF),
                alt=None if pd.isna(getattr(record, "ALT", None)) else str(record.ALT),
            )
            resolution = resolve_collision(
                drug, gene, mutation, [item.key() for item in alleles], collision_index
            )
            if resolution is not None:
                feature_mutation = resolution["feature_mutation"]
                collision_grade = resolution["grade"]
                collision_rule = resolution["reason"]
                if not resolution["resolved"]:
                    collision_log.append(
                        {
                            "uniqueid": sample,
                            "gene": gene,
                            "mutation": mutation,
                            "grade_used": resolution["grade"],
                            "reason": resolution["reason"],
                        }
                    )
        feature = f"{gene}:{feature_mutation}"
        present[feature].add(row)
        kind = consequence(
            mutation,
            indel_length=float(record.INDEL_LENGTH) if pd.notna(getattr(record, "INDEL_LENGTH", np.nan)) else None,
        )
        protein = parse_protein(mutation)
        amino = int(protein[1]) if protein else (
            int(record.AMINO_ACID_NUMBER) if pd.notna(getattr(record, "AMINO_ACID_NUMBER", np.nan)) else None
        )
        indel_match = _INDEL.match(str(mutation))
        indel_last = amino
        if amino is None and indel_match and int(indel_match.group(1)) > 0:
            c_pos = int(indel_match.group(1))
            span = len(indel_match.group(3))
            amino = (c_pos - 1) // 3 + 1
            indel_last = (c_pos + span - 2) // 3 + 1
        elif amino is not None:
            indel_last = amino
        catalogue = grades.get((drug, gene, feature_mutation)) or grades.get((drug, gene, mutation))
        catalogue_grade = collision_grade if collision_grade is not None else (
            None if catalogue is None else catalogue.get("grade_3rd")
        )
        grade, rule = grade_after_rules(
            drug=drug,
            gene=gene,
            catalogue_grade=catalogue_grade,
            consequence=kind,
            amino_acid_number=amino,
            indel_length=float(record.INDEL_LENGTH) if pd.notna(getattr(record, "INDEL_LENGTH", np.nan)) else None,
        )
        if collision_rule is not None:
            rule = collision_rule
        if feature not in meta:
            ref_aa = protein[0] if protein else None
            alt_aa = protein[2] if protein else None
            meta[feature] = {
                "feature_id": feature,
                "kind": "variant",
                "gene": gene,
                "mutation": feature_mutation,
                "cryptic_mutation": mutation,
                "consequence": kind,
                "amino_acid": amino,
                "blosum62": blosum62(ref_aa, alt_aa) if ref_aa and alt_aa and alt_aa != "*" else None,
                "grade_catalogue": catalogue_grade if catalogue_grade else "unlisted",
                "grade_after_rules": grade,
                "rule": rule,
                "grade_2nd": None if catalogue is None else catalogue.get("grade_2nd_reconstructed"),
                "gene_class": gene_classes.get(gene, "unassigned"),
                "rrdr_codon_distance": _rrdr_distance(amino) if gene == "rpoB" else None,
                "pocket_distance_angstrom": None
                if pocket_distance is None or amino is None or gene != "rpoB"
                else pocket_distance.get(amino),
                "protected": is_protected_grade(grade),
            }
        overlaps_rrdr = (
            amino is not None
            and indel_last is not None
            and not (indel_last < RRDR[0] or amino > RRDR[1])
        )
        if drug == "RIF" and gene == "rpoB" and overlaps_rrdr and is_nonsilent(kind):
            rrdr.add(row)
        large_deletion = kind == "inframe_indel" and indel_match is not None and len(indel_match.group(3)) >= 9
        if drug == "INH" and gene == "katG" and (
            kind in {"nonsense", "frameshift", "start_loss"} or large_deletion
        ):
            katg_lof.add(row)
        in_inha_window = False
        if drug == "INH" and loci is not None and gene in {"fabG1", "inhA"} and "inhA" in loci:
            window = inha_upstream_window(loci["inhA"])
            for allele in cryptic_alleles(
                genome, loci, gene=gene, mutation=mutation, ref=getattr(record, "REF", None), alt=getattr(record, "ALT", None)
            ):
                if window[0] <= allele.pos <= window[1]:
                    in_inha_window = True
                    break
        if drug == "INH" and gene in {"fabG1", "inhA"} and (kind == "promoter" or in_inha_window):
            inha_promoter.add(row)
        if drug == "INH" and gene == "ahpC" and kind == "promoter":
            ahpc_promoter.add(row)
        if drug == "INH" and gene == "katG" and (catalogue_grade == "3"):
            katg_g3.add(row)

    # Frequency filter. carrier_rows restricts the count to source rows.
    carrier_set = None if carrier_rows is None else set(int(row) for row in np.asarray(carrier_rows).tolist())
    kept = []
    rare_pools: dict[str, set[int]] = defaultdict(set)
    for feature, rows in present.items():
        count = len(rows) if carrier_set is None else sum(1 for row in rows if row in carrier_set)
        if count >= min_carriers:
            kept.append(feature)
        else:
            info = meta[feature]
            pool = f"rare_pool:{info['gene']}:{info['consequence']}"
            rare_pools[pool].update(rows)
            if pool not in meta:
                meta[pool] = {
                    "feature_id": pool,
                    "kind": "rare_pool",
                    "gene": info["gene"],
                    "mutation": None,
                    "consequence": info["consequence"],
                    "amino_acid": None,
                    "blosum62": None,
                    "grade_catalogue": "pooled_rare",
                    "grade_after_rules": "pooled_rare",
                    "rule": "frequency_pool",
                    "grade_2nd": None,
                    "gene_class": info["gene_class"],
                    "rrdr_codon_distance": None,
                    "pocket_distance_angstrom": None,
                    # A pool can mix grades. It is not treated as neutral and it
                    # is not protected unless every member would be, which we
                    # cannot guarantee, so the pool is editable and E3 will not
                    # zero it merely for being unlisted.
                    "protected": False,
                }
    kept = sorted(kept)
    pool_names = sorted(rare_pools)
    aggregate_rows = {
        "rpoB_RRDR_nonsilent_any": rrdr if drug == "RIF" else set(),
        "katG_LoF_any": katg_lof if drug == "INH" else set(),
        "inhA_promoter_any": inha_promoter if drug == "INH" else set(),
        "ahpC_comp_with_katG_G3": (ahpc_promoter & katg_g3) if drug == "INH" else set(),
    }
    # Drug-specific aggregates that are all zeros are still included so the
    # protected set is explicit.
    aggregate_names = [name for name in AGGREGATES if drug == "RIF" and name.startswith("rpoB") or drug == "INH" and name != "rpoB_RRDR_nonsilent_any"]
    if drug == "RIF":
        aggregate_names = ["rpoB_RRDR_nonsilent_any"]
    else:
        aggregate_names = ["katG_LoF_any", "inhA_promoter_any", "ahpC_comp_with_katG_G3"]
    for name in aggregate_names:
        meta[name] = {
            "feature_id": name,
            "kind": "aggregate",
            "gene": name.split("_")[0],
            "mutation": None,
            "consequence": "aggregate",
            "amino_acid": None,
            "blosum62": None,
            "grade_catalogue": "rule",
            "grade_after_rules": "2",
            "rule": name,
            "grade_2nd": None,
            "gene_class": "rule_aggregate",
            "rrdr_codon_distance": 0 if "RRDR" in name else None,
            "pocket_distance_angstrom": None,
            "protected": True,
        }
    locus_names = sorted(ambiguous_gene)
    for gene in locus_names:
        name = f"missingness:{gene}"
        meta[name] = {
            "feature_id": name,
            "kind": "missingness",
            "gene": gene,
            "mutation": None,
            "consequence": "missingness",
            "amino_acid": None,
            "blosum62": None,
            "grade_catalogue": "missingness",
            "grade_after_rules": "missingness",
            "rule": "missingness_indicator",
            "grade_2nd": None,
            "gene_class": gene_classes.get(gene, "unassigned"),
            "rrdr_codon_distance": None,
            "pocket_distance_angstrom": None,
            "protected": True,
        }

    column_names = kept + pool_names + aggregate_names + [f"missingness:{gene}" for gene in locus_names]
    n = len(sample_ids)
    matrix = np.zeros((n, len(column_names)), dtype=np.float64)
    columns = {name: index for index, name in enumerate(column_names)}
    for feature in kept:
        for row in present[feature]:
            matrix[row, columns[feature]] = 1.0
    for pool in pool_names:
        for row in rare_pools[pool]:
            matrix[row, columns[pool]] = 1.0
    for name in aggregate_names:
        for row in aggregate_rows[name]:
            matrix[row, columns[name]] = 1.0
    for gene in locus_names:
        for row in ambiguous_gene[gene]:
            matrix[row, columns[f"missingness:{gene}"]] = 1.0

    protected_flags = [bool(meta[name]["protected"]) for name in column_names]
    block_ids = linkage_blocks(matrix, column_names, protected_flags, threshold=linkage_r)
    records = []
    for name, block, flag in zip(column_names, block_ids, protected_flags):
        record = dict(meta[name])
        record["block_id"] = block
        record["protected"] = flag or bool(record["protected"])
        record["carriers"] = int(matrix[:, columns[name]].sum())
        records.append(record)
    feature_table = pd.DataFrame.from_records(records)
    return {
        "X": matrix,
        "y": y,
        "sample_ids": sample_ids,
        "lineage": lineages,
        "sample_block": blocks,
        "features": feature_table,
        "drug": drug,
        "collision_log": collision_log,
    }
