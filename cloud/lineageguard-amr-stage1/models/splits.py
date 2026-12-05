from __future__ import annotations

import numpy as np


class BlockLeakError(RuntimeError):
    pass


def assert_blocks_disjoint(left: np.ndarray, right: np.ndarray) -> None:
    overlap = set(left.tolist()) & set(right.tolist())
    if overlap:
        raise BlockLeakError(f"A genomic block is in more than one partition: {sorted(overlap)[:5]}")


def inner_splits(
    lineages: np.ndarray,
    y: np.ndarray,
    blocks: np.ndarray,
    *,
    min_resistant: int = 100,
    n_folds: int = 5,
    seed: int = 20261110,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Leave-one-source-lineage-out when a lineage has enough resistant isolates.

    Otherwise a block-stratified K-fold. A block is never in both sides.
    """
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    eligible = []
    for lineage in sorted(set(lineages.tolist())):
        resistant = int(((lineages == lineage) & (y == 1)).sum())
        if resistant >= min_resistant:
            eligible.append(lineage)
    if len(eligible) >= 1 and len(set(lineages.tolist())) >= 2:
        for lineage in eligible:
            val = np.flatnonzero(lineages == lineage)
            train = np.flatnonzero(lineages != lineage)
            if len(train) == 0 or len(val) == 0:
                continue
            assert_blocks_disjoint(blocks[train], blocks[val])
            folds.append((train, val))
        if folds:
            return folds
    return _block_kfold(y, blocks, n_folds=n_folds, seed=seed)


def _block_kfold(
    y: np.ndarray,
    blocks: np.ndarray,
    *,
    n_folds: int,
    seed: int,
) -> list[tuple[np.ndarray, np.ndarray]]:
    rng = np.random.default_rng(seed)
    order = sorted(set(blocks.tolist()))
    resistant = []
    susceptible = []
    for block in order:
        rows = np.flatnonzero(blocks == block)
        (resistant if y[rows].max() == 1 else susceptible).append(block)
    rng.shuffle(resistant)
    rng.shuffle(susceptible)
    folds: list[list[str]] = [[] for _ in range(n_folds)]
    for index, block in enumerate(resistant + susceptible):
        folds[index % n_folds].append(block)
    pairs = []
    for fold in folds:
        if not fold:
            continue
        val_mask = np.isin(blocks, fold)
        val = np.flatnonzero(val_mask)
        train = np.flatnonzero(~val_mask)
        if len(train) and len(val):
            assert_blocks_disjoint(blocks[train], blocks[val])
            pairs.append((train, val))
    if not pairs:
        raise RuntimeError("Could not form an inner split without splitting a block.")
    return pairs
