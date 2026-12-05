"""MANDATORY leakage test (PLAN_v5 section 4.2 #1 / task hard rule).

Fails if any test-clade isolate enters training, feature selection, or pool distances.
Source-LOCO only: no confirmatory target clade is used anywhere in the pilot.
"""
import numpy as np, pytest
from lgal.config import DEFAULT as cfg
from lgal.data import PairData
from lgal.features import FeatureBuilder
from lgal.split import grouped_split

def _setup():
    pair = PairData("ciprofloxacin")
    clades = pair.clade_list(min_n=cfg.min_pool)
    assert len(clades) >= 2, "need >=2 eligible source clades"
    held = clades[0]; others = clades[1:]
    idx = np.arange(len(pair.y))
    src_idx = idx[pair.mask(others)]
    held_idx = idx[pair.mask([held])]
    pool_rel, test_rel = grouped_split(pair.snp[held_idx], cfg.test_frac, seed=11)
    pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
    return pair, src_idx, pool_idx, test_idx

def test_split_disjoint():
    pair, src_idx, pool_idx, test_idx = _setup()
    assert set(pool_idx).isdisjoint(set(test_idx))
    assert set(src_idx).isdisjoint(set(test_idx))

def test_feature_selector_excludes_test():
    pair, src_idx, pool_idx, test_idx = _setup()
    # selector fit on L0 u A_r (here A_r empty -> src_idx); must never see T'
    acq_idx = pool_idx[:20]                       # pretend 20 acquired
    train_idx = np.concatenate([src_idx, acq_idx])
    fb = FeatureBuilder(pair, 500, 500).fit(train_idx)
    test_ids = set(np.asarray(pair.genome_ids)[test_idx].tolist())
    assert test_ids.isdisjoint(fb.selected_ids()), "test isolate entered feature selection!"

def test_pool_distance_excludes_test():
    from lgal.distances import pool_distance
    pair, src_idx, pool_idx, test_idx = _setup()
    pool_ids = set(np.asarray(pair.genome_ids)[pool_idx].tolist())
    test_ids = set(np.asarray(pair.genome_ids)[test_idx].tolist())
    assert pool_ids.isdisjoint(test_ids), "test isolate in pool distance set!"
    D = pool_distance(pair, pool_idx, np.arange(min(200, pair.snp.shape[1])))
    assert D.shape[0] == len(pool_idx)

def test_injected_leak_is_caught():
    """Positive control: if a test id is wrongly added to the selector fit set, the
    disjointness assertion must fail."""
    pair, src_idx, pool_idx, test_idx = _setup()
    bad_train = np.concatenate([src_idx, test_idx[:5]])   # deliberate leak
    fb = FeatureBuilder(pair, 500, 500).fit(bad_train)
    test_ids = set(np.asarray(pair.genome_ids)[test_idx].tolist())
    assert not test_ids.isdisjoint(fb.selected_ids()), "leak should have been detected"
