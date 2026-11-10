"""The prompt pack. Its keys are the Stage 3 whitelist and nothing else.

Tier and genomic position are filled only when the grade table has them.
Bootstrap stability is null: no per-block stability statistic was computed.
"""

from __future__ import annotations

from editors.action_space import ActionSpace

LLM_PACK_KEYS = (
    "block_id",
    "members",
    "grade_after_rules",
    "who_effect",
    "who_tier",
    "consequence",
    "blosum62",
    "rrdr_codon_distance",
    "pocket_distance_angstrom",
    "gene_class",
    "beta_sum",
    "source_carriers",
    "source_resistant_among_carriers",
    "source_susceptible_among_carriers",
    "stratum_carrier_fraction",
    "bootstrap_stability",
    "protected",
    "allowed_multipliers",
)
MEMBER_KEYS = ("gene", "cryptic_token", "who_variant", "genomic_position")


def llm_pack(
    editor_rows: list[dict],
    *,
    space: ActionSpace | None = None,
    catalogue: dict | None = None,
) -> list[dict]:
    space = space or ActionSpace()
    catalogue = catalogue or {}
    rows = []
    for row in editor_rows:
        members = []
        effects = []
        tiers = []
        for token in row.get("feature_ids") or []:
            if ":" in token:
                gene, mutation = token.split(":", 1)
            else:
                gene, mutation = token, None
            record = catalogue.get(f"{gene}|{mutation}", {}) if mutation else {}
            if record.get("effect"):
                effects.append(record["effect"])
            if record.get("tier"):
                tiers.append(str(record["tier"]))
            members.append(
                {
                    "gene": gene,
                    "cryptic_token": mutation,
                    "who_variant": record.get("who_variant"),
                    "genomic_position": record.get("genomic_position"),
                }
            )
        if not members:
            for gene in row.get("genes") or []:
                members.append({"gene": gene, "cryptic_token": None, "who_variant": None, "genomic_position": None})
        packed = {
            "block_id": row["block_id"],
            "members": members,
            "grade_after_rules": row.get("grade_after_rules"),
            "who_effect": sorted(set(effects)) or None,
            "who_tier": sorted(set(tiers)) or None,
            "consequence": row.get("consequences"),
            "blosum62": row.get("blosum62_min"),
            "rrdr_codon_distance": row.get("rrdr_codon_distance_min"),
            "pocket_distance_angstrom": row.get("pocket_distance_angstrom_min"),
            "gene_class": row.get("gene_classes"),
            "beta_sum": row.get("beta_sum"),
            "source_carriers": row.get("carriers"),
            "source_resistant_among_carriers": row.get("carrier_resistant"),
            "source_susceptible_among_carriers": row.get("carrier_susceptible"),
            "stratum_carrier_fraction": row.get("stratum_carrier_fraction"),
            "bootstrap_stability": None,
            "protected": row.get("protected"),
            "allowed_multipliers": list(space.allowed(row)),
        }
        if set(packed) != set(LLM_PACK_KEYS):
            raise RuntimeError("The LLM pack gained or lost a key.")
        rows.append(packed)
    return rows
