"""Fixed-hash split seeds and arm RNGs (PLAN_v6.0 §5.2, §6, §7.6, C7)."""
import zlib
import numpy as np

ARM_NAMES = [
    "B0_source", "B1_random", "B3_margin", "B6_typiclust", "LICA_v5",
    "B1s_stratrandom", "PPLD",
]
EVAL_SEEDS = list(range(2001, 2061))
SCREEN_SEEDS = [101, 103, 107, 109, 113]
RETIRED_SEEDS = [11, 23, 37, 53, 71]


def crc32_seed(s: str) -> int:
    return zlib.crc32(s.encode()) & 0xFFFFFFFF


def split_seed(species: str, drug: str, clade: str, s: int) -> int:
    return crc32_seed(f"v6-split|{species}|{drug}|{clade}|{s}")


def inner_split_seed(species: str, drug: str, clade: str, s: int) -> int:
    return crc32_seed(f"v6-inner|{species}|{drug}|{clade}|{s}")


def arm_rng_seed(seed: int, arm: str) -> int:
    return (seed * 97 + zlib.crc32(arm.encode()) % 1000)


def assert_eval_rng_distinct(arms=ARM_NAMES, seeds=EVAL_SEEDS):
    seen = {}
    for a in arms:
        for s in seeds:
            v = arm_rng_seed(s, a)
            if v in seen:
                raise AssertionError(f"RNG seed collision: {a},{s} vs {seen[v]}")
            seen[v] = (a, s)
    return len(seen)


def default_rng_for_arm(seed: int, arm: str):
    return np.random.default_rng(arm_rng_seed(seed, arm))
