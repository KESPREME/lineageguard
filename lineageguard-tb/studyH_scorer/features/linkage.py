from __future__ import annotations

import numpy as np


def linkage_blocks(
    matrix: np.ndarray,
    names: list[str],
    protected: list[bool],
    *,
    threshold: float = 0.9,
) -> list[str]:
    """Group columns with |r| >= threshold. Protected columns are not merged
    with unprotected columns. Block ids are stable under column order.
    """
    n_features = matrix.shape[1]
    if n_features == 0:
        return []
    parent = list(range(n_features))

    def find(item: int) -> int:
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(left: int, right: int) -> None:
        if protected[left] != protected[right]:
            return
        ra, rb = find(left), find(right)
        if ra == rb:
            return
        if names[ra] < names[rb]:
            parent[rb] = ra
        else:
            parent[ra] = rb

    if n_features > 1 and matrix.shape[0] > 1:
        # Constant columns produce NaN correlations and stay unmerged.
        corr = np.corrcoef(matrix, rowvar=False)
        if n_features == 1:
            corr = np.array([[np.nan]])
        for i in range(n_features):
            for j in range(i + 1, n_features):
                value = corr[i, j]
                if np.isfinite(value) and abs(value) >= threshold:
                    union(i, j)
    roots: dict[int, list[int]] = {}
    for index in range(n_features):
        roots.setdefault(find(index), []).append(index)
    ordered = sorted(roots, key=lambda root: names[root])
    block_of = [""] * n_features
    for number, root in enumerate(ordered, start=1):
        block = f"B{number:04d}"
        for index in roots[root]:
            block_of[index] = block
    return block_of
