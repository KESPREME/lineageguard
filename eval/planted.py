"""S5 planted-confounder scores. These are not used to tune the real pipeline."""

from __future__ import annotations


def selectivity(flagged_neutral: int, n_neutral: int, flagged_genuine: int, n_genuine: int) -> dict:
    recall_neutral = flagged_neutral / n_neutral if n_neutral else float("nan")
    false_genuine = flagged_genuine / n_genuine if n_genuine else float("nan")
    denominator = flagged_neutral + flagged_genuine
    precision_neutral = flagged_neutral / denominator if denominator else float("nan")
    # High only when neutral proxies are flagged and genuine determinants are not.
    index = recall_neutral * (1.0 - false_genuine) if n_neutral and n_genuine else float("nan")
    return {
        "recall_neutral_proxies": recall_neutral,
        "false_flag_rate_genuine": false_genuine,
        "precision_neutral_proxies": precision_neutral,
        "selectivity": index,
    }


def planted_dataset(n_per_lineage: int = 80, seed: int = 20261110) -> dict:
    """Two lineages, one shared cause, one lineage proxy, one lineage-specific cause.

    The proxy is synonymous and Group 4. The lineage-specific cause is an
    unlisted missense. E3's pre-specified rule may attenuate only the proxy.
    E1 attenuates every lineage-associated unprotected feature, including the
    genuine lineage-specific cause.
    """
    import numpy as np

    rng = np.random.default_rng(seed)
    lineage = np.array(["L2"] * n_per_lineage + ["L4"] * n_per_lineage)
    n = len(lineage)
    shared = rng.binomial(1, 0.35, size=n)
    proxy = (lineage == "L2").astype(int)
    specific = np.zeros(n, dtype=int)
    specific[lineage == "L4"] = rng.binomial(1, 0.55, size=n_per_lineage)
    logit = -1.2 + 2.4 * shared + 2.2 * specific
    probability = 1 / (1 + np.exp(-logit))
    y = rng.binomial(1, probability)
    X = np.column_stack([shared, proxy, specific]).astype(float)
    features = [
        {
            "feature_id": "rpoB:S450L",
            "block_id": "B1",
            "protected": True,
            "grade_after_rules": ["1"],
            "consequences": ["missense"],
            "role": "shared_cause",
        },
        {
            "feature_id": "rpoC:L34L",
            "block_id": "B2",
            "protected": False,
            "grade_after_rules": ["4"],
            "consequences": ["synonymous"],
            "role": "neutral_proxy",
        },
        {
            "feature_id": "rpoA:G12D",
            "block_id": "B3",
            "protected": False,
            "grade_after_rules": ["unlisted"],
            "consequences": ["missense"],
            "role": "genuine_lineage_specific",
        },
    ]
    return {"X": X, "y": y, "lineage": lineage, "features": features}
