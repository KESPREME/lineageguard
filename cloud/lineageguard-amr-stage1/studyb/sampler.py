"""Support and query draws. Blocks never sit in both sets."""

from __future__ import annotations

import numpy as np


def _groups(block_ids: np.ndarray) -> dict[str, np.ndarray]:
    groups: dict[str, list[int]] = {}
    for index, block in enumerate(np.asarray(block_ids).tolist()):
        groups.setdefault(str(block), []).append(index)
    return {key: np.asarray(value, dtype=int) for key, value in groups.items()}


def draw_support(
    block_ids: np.ndarray,
    y: np.ndarray,
    n: int,
    seed: int,
    *,
    max_redraws: int = 200,
) -> dict:
    """Sample whole blocks until exactly n isolates, with at least 2 R and 2 S.

    A candidate that cannot reach n, or that fails the class counts, is discarded
    and the next seed in the stream is tried. The redraw rate is failed attempts
    divided by attempts.
    """
    y = np.asarray(y)
    groups = _groups(block_ids)
    names = list(groups)
    rng = np.random.default_rng(seed)
    attempts = 0
    failures = 0
    for _ in range(max_redraws):
        attempts += 1
        order = rng.permutation(len(names))
        chosen: list[str] = []
        rows: list[int] = []
        for position in order:
            block = names[int(position)]
            members = groups[block]
            if len(rows) + len(members) > n:
                continue
            chosen.append(block)
            rows.extend(int(index) for index in members.tolist())
            if len(rows) == n:
                break
        if len(rows) != n:
            failures += 1
            continue
        outcome = y[np.asarray(rows, dtype=int)]
        if int((outcome == 1).sum()) < 2 or int((outcome == 0).sum()) < 2:
            failures += 1
            continue
        return {
            "support_blocks": chosen,
            "support_rows": np.asarray(rows, dtype=int),
            "attempts": attempts,
            "failures": failures,
            "redraw_rate": failures / attempts,
        }
    raise RuntimeError(f"No valid support draw in {max_redraws} attempts.")


def neighbour_blocks(support_blocks: list[str], block12_to_block25: dict[str, str]) -> set[str]:
    """Other 12-SNP blocks that share a 25-SNP block with the support.

    A 12-SNP clustering puts isolates more than 12 SNPs apart in different
    blocks. The next coarser partition already on disk is the 25-SNP block.
    Sharing that partition is the neighbour relation used here.
    """
    coarse = {block12_to_block25[block] for block in support_blocks if block in block12_to_block25}
    return {block for block, group in block12_to_block25.items() if group in coarse}


def query_rows(
    block_ids: np.ndarray,
    in_target: np.ndarray,
    excluded_blocks: set[str],
) -> np.ndarray:
    block_ids = np.asarray(block_ids)
    keep = in_target & np.array([str(block) not in excluded_blocks for block in block_ids.tolist()])
    return np.flatnonzero(keep)
