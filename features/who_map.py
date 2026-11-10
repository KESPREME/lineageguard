"""Join WHO graded-list rows to CRyPTIC tokens on genomic alleles.

The string join is kept and counted. It is not the grade that the feature
matrix uses once this map has been built.
"""

from __future__ import annotations

import re
from collections import defaultdict

import pandas as pd

from features.alleles import (
    AA1_TO_CODONS,
    AA3,
    CODON,
    Allele,
    Locus,
    cryptic_alleles,
    left_normalize,
    parse_positions,
    reference_codon,
    who_snv_allele,
    _indel_alleles,
)
from features.catalogue import canonical_cryptic_key

_PROT = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2}|\*)$"
)
_START = re.compile(r"^(?P<gene>[A-Za-z0-9]+)_p\.(?:Met1\?|0\?)$")
_LOF = re.compile(r"^(?P<gene>[A-Za-z0-9]+)_(?P<kind>LoF|deletion)$")
_NUC_INDEL = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<start>-?\d+)(?:_(?P<end>-?\d+))?(?P<op>del|dup|ins|delins)(?P<seq>[ACGT]*)$"
)


def loci_from_config(config: dict) -> dict[str, Locus]:
    found: dict[str, Locus] = {}
    for entries in config["loci"].values():
        for entry in entries:
            found[entry["gene"]] = Locus(
                gene=entry["gene"],
                start=int(entry["start"]),
                end=int(entry["end"]),
                strand=entry["strand"],
            )
    return found


def load_genome(path) -> str:
    parts = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            parts.append(line.strip().upper())
    return "".join(parts)


def _codon_positions(locus: Locus, amino: int) -> set[int]:
    if locus.strand == "+":
        start = locus.start + (amino - 1) * 3
        return {start, start + 1, start + 2}
    five = locus.five_prime - (amino - 1) * 3
    return {five, five - 1, five - 2}


def _position_mode(changed: set[int], who: set[int], codon: set[int]) -> str | None:
    """How a codon agrees with the WHO position list.

    In this workbook the list is not always exactly the substituted bases.
    It sometimes includes the other bases of the codon, sometimes the one
    base on the low side of the codon, and sometimes only one of several
    substituted bases. A codon is accepted only when the two sets still
    name that codon.
    """
    if not changed or not who:
        return None
    if changed == who:
        return "exact"
    if changed == {pos + 1 for pos in who}:
        return "who_positions_plus_one"
    upstream = {min(codon) - 1}
    if changed.issubset(who) and (who - codon).issubset(upstream):
        return "who_lists_extra_codon_bases"
    if who.issubset(changed | upstream) and (who & changed):
        return "who_lists_subset_of_changes"
    return None


NUCLEOTIDE_LEVEL_GENES = {"fabG1", "furA", "aftA"}


def codon_check(genome: str, locus: Locus, amino: int, ref_aa: str, who_positions: list[int]) -> dict:
    """Reference-codon check used for protein-level genes.

    A row is codon-verified when the H37Rv codon translates to WHO's reference
    amino acid and at least one listed genomic position lies in that codon.
    """
    codon = reference_codon(genome, locus, amino)
    translated = CODON.get(codon)
    codon_pos = _codon_positions(locus, amino)
    in_codon = sorted(set(who_positions) & codon_pos)
    return {
        "reference_codon": codon,
        "translated": translated,
        "codon_positions": sorted(codon_pos),
        "positions_in_codon": in_codon,
        "verified": bool(codon) and translated == ref_aa and bool(in_codon),
    }


def _protein_alleles(
    genome: str,
    locus: Locus,
    amino: int,
    ref_aa: str,
    alt_aa: str,
    who_positions: list[int],
) -> tuple[list[tuple[list[Allele], str]], str | None]:
    codon = reference_codon(genome, locus, amino)
    translated = CODON.get(codon)
    if not codon or translated != ref_aa:
        return [], f"reference_codon_{codon or 'missing'}_translates_{translated}"
    wanted = set(who_positions)
    codon_pos = _codon_positions(locus, amino)
    matches: list[tuple[list[Allele], str]] = []
    for alt_codon in AA1_TO_CODONS.get(alt_aa, []):
        changed: list[Allele] = []
        for index, (left, right) in enumerate(zip(codon, alt_codon)):
            if left == right:
                continue
            c_pos = (amino - 1) * 3 + index + 1
            from features.alleles import _snv_allele

            changed.append(_snv_allele(locus, c_pos, left, right))
        if not changed:
            continue
        mode = _position_mode({item.pos for item in changed}, wanted, codon_pos)
        if mode is None:
            continue
        matches.append((changed, mode))
    if not matches:
        return [], "no_codon_matches_who_positions"
    return matches, None


def _who_indel_allele(genome: str, locus: Locus, match: re.Match) -> tuple[Allele | None, str | None]:
    op = match.group("op")
    seq = (match.group("seq") or "").upper()
    start = int(match.group("start"))
    if op == "dup":
        op = "ins"
        if not seq:
            return None, "dup_without_sequence"
    if op == "delins":
        return None, "delins_not_decomposed"
    if op == "ins" and not seq:
        return None, "insertion_without_sequence"
    if op == "del" and not seq:
        return None, "deletion_without_sequence"
    alleles = _indel_alleles(genome, locus, start, "ins" if op == "ins" else "del", seq)
    if len(alleles) != 1:
        return None, "indel_normalisation_failed"
    return alleles[0], None


def index_cryptic_tokens(
    mutations: pd.DataFrame,
    loci: dict[str, Locus],
    genome: str,
) -> tuple[dict[frozenset, list[dict]], dict[tuple[str, str], int]]:
    """Allele-set index and a (gene, mutation) -> row count, null calls excluded."""
    frame = mutations
    if "GENE" not in frame.columns or "MUTATION" not in frame.columns:
        frame = frame.reset_index()
    by_set: dict[frozenset, list[dict]] = defaultdict(list)
    counts: dict[tuple[str, str], int] = defaultdict(int)
    usable = frame[frame["GENE"].isin(loci) & ~frame["IS_NULL"].fillna(False).astype(bool)]
    for (gene, mutation, ref, alt), group in usable.groupby(
        ["GENE", "MUTATION", "REF", "ALT"], dropna=False, sort=False
    ):
        counts[(str(gene), str(mutation))] += int(len(group))
        ref_value = None if pd.isna(ref) else str(ref)
        alt_value = None if pd.isna(alt) else str(alt)
        alleles = cryptic_alleles(
            genome,
            loci,
            gene=str(gene),
            mutation=str(mutation),
            ref=ref_value,
            alt=alt_value,
        )
        if not alleles:
            continue
        by_set[frozenset(item.key() for item in alleles)].append(
            {"gene": str(gene), "mutation": str(mutation), "rows": int(len(group))}
        )
    return by_set, counts


def _feature_rule(variant: str) -> str | None:
    if variant == "RRDR":
        return "rpoB_RRDR_nonsilent_any"
    start = _START.match(variant)
    if start:
        gene = start.group("gene")
        if gene == "katG":
            return "katG_LoF_any"
        return f"{gene}_start_loss"
    lof = _LOF.match(variant)
    if lof:
        gene = lof.group("gene")
        kind = lof.group("kind")
        if gene == "katG" and kind == "LoF":
            return "katG_LoF_any"
        if gene == "katG" and kind == "deletion":
            return "katG_LoF_any"
        return f"{gene}_{kind}"
    return None


def map_catalogue(
    catalogue: pd.DataFrame,
    mutations: pd.DataFrame,
    loci: dict[str, Locus],
    genome: str,
) -> dict:
    by_set, counts = index_cryptic_tokens(mutations, loci, genome)
    rows_out = []
    for record in catalogue.to_dict(orient="records"):
        variant = str(record["who_variant"])
        positions = parse_positions(record.get("genomic_position"))
        string_key = canonical_cryptic_key(variant)
        string_rows = 0 if string_key is None else counts.get(string_key, 0)
        mapped_tokens: list[dict] = []
        reason = None
        how = None
        codon_info = {
            "reference_codon": None,
            "translated": None,
            "positions_in_codon": [],
            "position_agreement": None,
        }
        feature_rule = _feature_rule(variant)
        if feature_rule is not None:
            how = "aggregate_rule"
            mapped_tokens = []
        else:
            snv = who_snv_allele(loci, variant, record.get("genomic_position"))
            protein = _PROT.match(variant)
            indel = _NUC_INDEL.match(variant)
            allele_set: frozenset | None = None
            if snv is not None:
                genome_base = genome[snv.pos - 1] if 0 < snv.pos <= len(genome) else ""
                if genome_base != snv.ref:
                    reason = f"genome_base_{genome_base}_not_{snv.ref}"
                else:
                    allele_set = frozenset([snv.key()])
                    how = "nucleotide_position"
            elif protein:
                gene = protein.group("gene")
                locus = loci.get(gene)
                ref_aa = AA3.get(protein.group("ref"))
                alt_aa = "*" if protein.group("alt") == "*" else AA3.get(protein.group("alt"))
                if locus is None or ref_aa is None or alt_aa is None:
                    reason = "gene_not_in_study_loci" if locus is None else "amino_acid_unparsed"
                else:
                    amino = int(protein.group("pos"))
                    check = codon_check(genome, locus, amino, ref_aa, positions)
                    codon_info = {
                        "reference_codon": check["reference_codon"],
                        "translated": check["translated"],
                        "positions_in_codon": check["positions_in_codon"],
                        "position_agreement": None,
                    }
                    candidates, reason = _protein_alleles(
                        genome, locus, amino, ref_aa, alt_aa, positions
                    )
                    seen = set()
                    modes = []
                    for alleles, mode in candidates:
                        modes.append(mode)
                        for token in by_set.get(frozenset(item.key() for item in alleles), []):
                            identity = (token["gene"], token["mutation"])
                            if identity in seen:
                                continue
                            seen.add(identity)
                            mapped_tokens.append(token)
                    nucleotide_level = gene in NUCLEOTIDE_LEVEL_GENES
                    if mapped_tokens and nucleotide_level:
                        how = "codon_positions:" + ",".join(sorted(set(modes)))
                        codon_info["position_agreement"] = how
                        allele_set = None
                    elif mapped_tokens and check["verified"]:
                        how = "amino_acid_level_match_codon_verified"
                        codon_info["position_agreement"] = "codon_positions:" + ",".join(sorted(set(modes)))
                        allele_set = None
                    elif (
                        not nucleotide_level
                        and check["verified"]
                        and string_key is not None
                        and string_rows > 0
                    ):
                        # Protein-level genes are graded by amino-acid name.
                        # The position list is not the join key. The codon
                        # check above is what makes the name usable.
                        how = "amino_acid_level_match_codon_verified"
                        codon_info["position_agreement"] = "name_only_codon_verified"
                        mapped_tokens = [
                            {"gene": string_key[0], "mutation": string_key[1], "rows": string_rows}
                        ]
                        reason = None
                    elif nucleotide_level and reason == "no_codon_matches_who_positions":
                        reason = "nucleotide_level_gene_requires_position_match"
            elif indel:
                locus = loci.get(indel.group("gene"))
                if locus is None:
                    reason = "gene_not_in_study_loci"
                else:
                    allele, reason = _who_indel_allele(genome, locus, indel)
                    if allele is not None:
                        allele_set = frozenset([allele.key()])
                        how = "left_normalised_indel"
            else:
                reason = "unrecognised_variant_string"
            if allele_set is not None:
                mapped_tokens = by_set.get(allele_set, [])
                if not mapped_tokens:
                    reason = "allele_not_in_cryptic_table"
        observed = bool(mapped_tokens) or string_rows > 0
        if feature_rule is not None:
            # Observed when any non-null token of that gene is in the table.
            # The aggregate itself is a rule, not a token.
            gene_name = "rpoB" if variant == "RRDR" else variant.split("_")[0]
            observed = any(gene == gene_name for gene, _mutation in counts)
        mapped = how is not None and (bool(mapped_tokens) or feature_rule is not None)
        if mapped:
            reason = None
        rows_out.append(
            {
                "drug": record["drug"],
                "variant": variant,
                "gene": record.get("gene"),
                "effect": record.get("effect"),
                "tier": record.get("tier"),
                "grade": record.get("grade_3rd"),
                "positions": positions,
                "how": how,
                "feature_rule": feature_rule,
                "mapped": mapped,
                "observed": observed,
                "string_join_rows": string_rows,
                "string_key": None if string_key is None else list(string_key),
                "tokens": mapped_tokens,
                "reason": reason,
                "reference_codon": codon_info["reference_codon"],
                "translated": codon_info["translated"],
                "positions_in_codon": codon_info["positions_in_codon"],
                "position_agreement": codon_info["position_agreement"],
            }
        )
    return {"rows": rows_out, "token_counts": {f"{g}:{m}": n for (g, m), n in counts.items()}}


def token_grade_lookup(mapped_rows: list[dict], catalogue: pd.DataFrame) -> tuple[dict, list[dict]]:
    """(drug, cryptic gene, cryptic mutation) -> catalogue record, plus conflicts.

    A token claimed by two grades is not given either grade. The additional
    rules then see it as unlisted.
    """
    by_variant = {
        (record["drug"], str(record["who_variant"])): record
        for record in catalogue.to_dict(orient="records")
    }
    claims: dict[tuple, list[dict]] = defaultdict(list)
    for row in mapped_rows:
        if not row["mapped"] or row["feature_rule"]:
            continue
        for token in row["tokens"]:
            key = (row["drug"], token["gene"], token["mutation"])
            claims[key].append(row)
    lookup = {}
    conflicts = []
    for key, claim_rows in claims.items():
        grades = {row["grade"] for row in claim_rows}
        if len(grades) != 1:
            # One CRyPTIC token can mix two nucleotide alleles. The feature
            # matrix has one column for that token, so it cannot carry both
            # grades. The lower group number is the more resistance-associated
            # grade. Using it keeps a Group 1 allele from being treated as unlisted.
            conflicts.append(
                {
                    "drug": key[0],
                    "gene": key[1],
                    "mutation": key[2],
                    "grades": sorted(g for g in grades if g is not None),
                    "variants": [row["variant"] for row in claim_rows],
                    "grade_used": min(g for g in grades if g is not None),
                }
            )
            chosen = min(claim_rows, key=lambda row: int(row["grade"]))
        else:
            chosen = claim_rows[0]
        source = dict(by_variant[(key[0], chosen["variant"])])
        if len(grades) != 1:
            source["grade_conflict"] = sorted(g for g in grades if g is not None)
        lookup[key] = source
    return lookup, conflicts


def summarise(mapped_rows: list[dict]) -> dict:
    by_drug: dict[str, dict] = {}
    unmapped_observed = []
    for drug in ("RIF", "INH"):
        subset = [row for row in mapped_rows if row["drug"] == drug]
        grades: dict[str, dict] = {}
        for grade in sorted({row["grade"] or "none" for row in subset}):
            group = [row for row in subset if (row["grade"] or "none") == grade]
            grades[grade] = {
                "rows": len(group),
                "rows_mapped": sum(1 for row in group if row["mapped"]),
                "rows_observed": sum(1 for row in group if row["observed"]),
                "rows_unmapped": sum(1 for row in group if not row["mapped"]),
                "rows_unmapped_and_observed": sum(
                    1 for row in group if (not row["mapped"]) and row["observed"]
                ),
            }
        by_drug[drug] = {
            "rows": len(subset),
            "by_grade": grades,
            "string_join_hit_rows": sum(1 for row in subset if row["string_join_rows"] > 0),
            "position_or_rule_mapped_rows": sum(1 for row in subset if row["mapped"]),
        }
    for row in mapped_rows:
        if row["grade"] in {"1", "2"} and (not row["mapped"]) and row["observed"]:
            unmapped_observed.append(
                {
                    "drug": row["drug"],
                    "variant": row["variant"],
                    "grade": row["grade"],
                    "positions": row["positions"],
                    "reason": row["reason"],
                    "string_key": row["string_key"],
                    "string_join_rows": row["string_join_rows"],
                }
            )
    return {"by_drug": by_drug, "group12_unmapped_and_observed": unmapped_observed}
