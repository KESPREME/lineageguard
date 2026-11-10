"""Position-specific grades when one CRyPTIC protein token covers two alleles.

A resolvable call takes the grade of the matching genomic allele. A call that
cannot be resolved takes the most severe grade (the lower group number) and
is logged. Over-protection shrinks the editable set. Under-protection could
attenuate a Group 1 determinant.
"""

from __future__ import annotations

from collections import defaultdict

from features.alleles import Locus, complement, who_snv_allele


def _feature_mutation(locus: Locus, pos: int, genomic_ref: str, genomic_alt: str) -> str:
    if locus.strand == "+":
        c_pos = pos - locus.start + 1 if pos >= locus.start else pos - locus.start
        coding_ref, coding_alt = genomic_ref, genomic_alt
    else:
        c_pos = locus.five_prime - pos + 1 if pos <= locus.five_prime else locus.five_prime - pos
        coding_ref, coding_alt = complement(genomic_ref), complement(genomic_alt)
    return f"c.{c_pos}{coding_ref}>{coding_alt}"


def build_collision_index(mapped_rows: list[dict], loci: dict[str, Locus]) -> dict[tuple, list[dict]]:
    """(drug, cryptic gene, cryptic mutation) -> allele-specific claims.

    Only tokens claimed at more than one grade are collisions.
    """
    grouped: dict[tuple, list[dict]] = defaultdict(list)
    for row in mapped_rows:
        if not row.get("mapped") or row.get("feature_rule"):
            continue
        allele = who_snv_allele(loci, row["variant"], row.get("positions"))
        if allele is None:
            continue
        for token in row.get("tokens") or []:
            locus = loci.get(token["gene"])
            if locus is None:
                continue
            grouped[(row["drug"], token["gene"], token["mutation"])].append(
                {
                    "variant": row["variant"],
                    "grade": str(row["grade"]),
                    "allele_key": allele.key(),
                    "feature_mutation": _feature_mutation(locus, allele.pos, allele.ref, allele.alt),
                }
            )
    index = {}
    for key, claims in grouped.items():
        grades = {item["grade"] for item in claims if item["grade"] not in {"None", "nan"}}
        if len(grades) < 2:
            continue
        # One allele key can be listed twice if two catalogue rows share it. Keep the first.
        kept = []
        seen = set()
        for item in claims:
            if item["allele_key"] in seen:
                continue
            seen.add(item["allele_key"])
            kept.append(item)
        if len(kept) >= 2:
            index[key] = kept
    return index


def resolve_collision(
    drug: str,
    gene: str,
    mutation: str,
    sample_alleles: list[tuple[int, str, str]],
    index: dict[tuple, list[dict]],
) -> dict | None:
    """Return a resolution, or None when this token is not a collision."""
    claims = index.get((drug, gene, mutation))
    if not claims:
        return None
    keys = set(sample_alleles)
    matched = [claim for claim in claims if claim["allele_key"] in keys]
    if len(matched) == 1:
        claim = matched[0]
        return {
            "resolved": True,
            "feature_mutation": claim["feature_mutation"],
            "grade": claim["grade"],
            "who_variant": claim["variant"],
            "reason": "position_specific",
        }
    severe = min(claims, key=lambda claim: int(claim["grade"]))
    return {
        "resolved": False,
        "feature_mutation": mutation,
        "grade": severe["grade"],
        "who_variant": severe["variant"],
        "reason": "unresolved_most_severe",
        "claims": [claim["variant"] for claim in claims],
    }
