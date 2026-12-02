"""Central configuration for LineageGuard-AL v5 pilot.

Values follow PLAN_v5.md. Confirmatory work uses 10 seeds; the week-1-2 pilot
uses 5 seeds (PLAN_v5 section 5.1). Nothing here is tuned on any test/target clade.
"""
from dataclasses import dataclass, field
from typing import List

# Deterministic seeds. CONFIRMATORY runs must average all 10 (PLAN_v5 section 4.2 #5).
CONFIRMATORY_SEEDS: List[int] = [11, 23, 37, 53, 71, 97, 113, 131, 151, 173]
# The pilot (PLAN_v5 section 5.1 "5 seeds") uses the first 5.
PILOT_SEEDS: List[int] = CONFIRMATORY_SEEDS[:5]

@dataclass
class LGBMParams:
    # Shared small-sample LightGBM defaults (PLAN_v5 section 2.5).
    min_child_samples: int = 5
    min_sum_hessian_in_leaf: float = 0.5
    max_depth: int = 5
    num_leaves: int = 15
    colsample_bytree: float = 0.5
    reg_lambda: float = 5.0
    learning_rate: float = 0.05
    n_estimators: int = 200

@dataclass
class Config:
    # Feature blocks (PLAN_v5 section 2.1 item 4 / changelog 4).
    n_pangenome: int = 2500
    n_snp: int = 2500
    # Committee (PLAN_v5 section 2.1): 5 stratified-bootstrap LightGBM + 1 L2-logit.
    n_lgbm: int = 5
    # Locked update rule (PLAN_v5 section 2.5): W = n_S / m_0.
    m0: int = 100                # LOCKED (v5 pilot grid; PLAN_v5.1 section 2)
    w_cap: float = 10.0          # PLAN_v5.1 C6 per-sample target weight cap
    m0_grid: tuple = (25, 50, 100)
    update_family: str = "joint_weighted"  # vs "init_score_residual"
    # LICA v5 (PLAN_v5 section 2.3).
    gamma: float = 0.50          # only LICA scalar; grid {0.25,0.50,0.75}
    gamma_grid: tuple = (0.25, 0.50, 0.75)
    eps0: float = 0.05           # coverage floor
    # Budget (PLAN_v5 section 5.1 Days 3-10 / section 2.1).
    batch: int = 10
    budget_grid: tuple = (0, 10, 20, 30, 40, 50)
    n_rounds: int = 5            # acquisition rounds (B=10..50)
    primary_horizon: int = 50
    # Split rule.
    test_frac: float = 0.30      # grouped 70/30 pool/test
    min_pool: int = 150          # eligibility N_pool>=150 (PLAN_v5 section 3)
    min_clade_n: int = 215       # PLAN_v5.1 C3: n>=215 so floor(0.7n)>=150
    aug_gap_min: float = 0.10    # PLAN_v5.1 C1 headroom gate (augmented gap)
    refit_filter: bool = True    # PLAN_v5.1 C5 refit on L0 u A_r each round
    # EPIG predictive-target subsample (for speed; x* drawn from pool).
    epig_xstar_max: int = 300
    lgbm: LGBMParams = field(default_factory=LGBMParams)

    # Headroom screen gates (PLAN_v5 section 3 source-LOCO pair screen).
    auroc_lo: float = 0.58
    auroc_hi: float = 0.88
    napr_lo: float = 0.15
    napr_hi: float = 0.85
    oracle_gap_min: float = 0.10     # headroom
    k2_random_gain_min: float = 0.03 # random B=50 vs B=0

    # AL-signal go rule (PLAN_v5 section 5.1 rule 3).
    al_margin: float = 0.005

DEFAULT = Config()

# PLAN_v6.0 seeds (do not reuse retired or confirmatory lists for new work).
V6_SCREEN_SEEDS = [101, 103, 107, 109, 113]
V6_EVAL_SEEDS = list(range(2001, 2061))
V6_RETIRED_SEEDS = [11, 23, 37, 53, 71]
V6_MAX_EVAL_PAIRS = 4
V6_MIN_PASS_PAIRS = 3
