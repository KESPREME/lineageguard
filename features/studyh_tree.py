"""Label-free clade-restriction mask.

Fitch origin counts and a PC kNN check. Genotypes only. No phenotype is read
here, and no allele is given weight 0.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class NewickTree:
    children: list[list[int]]
    leaf_of: dict[str, int]
    postorder: list[int] = field(default_factory=list)

    @property
    def n_nodes(self) -> int:
        return len(self.children)

    @property
    def leaves(self) -> list[int]:
        return [index for index, kids in enumerate(self.children) if not kids]


def parse_newick(text: str) -> NewickTree:
    """Parse a Newick string with branch lengths and support labels."""
    import sys

    data = text.strip()
    if data.endswith(";"):
        data = data[:-1]
    children: list[list[int]] = []
    names: list[str | None] = []
    sys.setrecursionlimit(max(sys.getrecursionlimit(), len(data) // 2 + 1000))

    def add(name: str | None = None) -> int:
        children.append([])
        names.append(name)
        return len(children) - 1

    def consume_length(cursor: int) -> int:
        if cursor < len(data) and data[cursor] == ":":
            cursor += 1
            while cursor < len(data) and data[cursor] not in ",)":
                cursor += 1
        return cursor

    def parse_node(start: int) -> tuple[int, int]:
        if data[start] != "(":
            cursor = start
            while cursor < len(data) and data[cursor] not in ",:)":
                cursor += 1
            return add(data[start:cursor] or None), consume_length(cursor)
        node = add()
        cursor = start + 1
        while True:
            child, cursor = parse_node(cursor)
            children[node].append(child)
            if cursor >= len(data):
                raise ValueError(f"Newick parse failed at {cursor}")
            if data[cursor] == ",":
                cursor += 1
                continue
            if data[cursor] == ")":
                cursor += 1
                break
            raise ValueError(f"Newick parse failed at {cursor}")
        while cursor < len(data) and data[cursor] not in ",:)":
            cursor += 1
        return node, consume_length(cursor)

    root, end = parse_node(0)
    if end != len(data):
        raise ValueError(f"Newick trailing text at {end}")
    leaf_of = {name: index for index, name in enumerate(names) if name and not children[index]}
    tree = NewickTree(children=children, leaf_of=leaf_of)
    seen: set[int] = set()

    def walk(node: int) -> None:
        for child in children[node]:
            walk(child)
        if node not in seen:
            seen.add(node)
            tree.postorder.append(node)

    walk(root)
    return tree


def fitch_origins(tree: NewickTree, presence: np.ndarray) -> np.ndarray:
    """Minimum origin counts for binary characters.

    `presence` is (n_leaves_in_tree_order, n_alleles), aligned to
    `sorted(tree.leaf_of)`. A leaf missing from `presence` is absent.
    The return value has one origin count per allele.
    """
    order = sorted(tree.leaf_of)
    if presence.shape[0] != len(order):
        raise ValueError("presence rows must match the tree's named leaves")
    n_alleles = int(presence.shape[1])
    has0 = np.zeros((tree.n_nodes, n_alleles), dtype=bool)
    has1 = np.zeros((tree.n_nodes, n_alleles), dtype=bool)
    for row, name in enumerate(order):
        has1[tree.leaf_of[name]] = presence[row]
        has0[tree.leaf_of[name]] = ~presence[row]
    changes = np.zeros(n_alleles, dtype=int)
    for node in tree.postorder:
        kids = tree.children[node]
        if not kids:
            continue
        inter0 = np.ones(n_alleles, dtype=bool)
        inter1 = np.ones(n_alleles, dtype=bool)
        union0 = np.zeros(n_alleles, dtype=bool)
        union1 = np.zeros(n_alleles, dtype=bool)
        for child in kids:
            inter0 &= has0[child]
            inter1 &= has1[child]
            union0 |= has0[child]
            union1 |= has1[child]
        empty = ~(inter0 | inter1)
        changes += empty.astype(int)
        has0[node] = np.where(empty, union0, inter0)
        has1[node] = np.where(empty, union1, inter1)
    return changes


def knn_median_frequency(pcs: np.ndarray, presence: np.ndarray, k: int = 20) -> np.ndarray:
    """Median frequency of each allele among carriers' k nearest other isolates."""
    from sklearn.neighbors import NearestNeighbors

    if pcs.shape[0] != presence.shape[0]:
        raise ValueError("PC rows and presence rows differ")
    n_neighbors = min(k + 1, pcs.shape[0])
    neighbors = NearestNeighbors(n_neighbors=n_neighbors, metric="euclidean")
    neighbors.fit(pcs)
    index = neighbors.kneighbors(return_distance=False)[:, 1:]
    out = np.zeros(presence.shape[1], dtype=float)
    for allele in range(presence.shape[1]):
        carriers = np.flatnonzero(presence[:, allele])
        if carriers.size == 0:
            out[allele] = 0.0
            continue
        nearby = presence[index[carriers], allele]
        out[allele] = float(np.median(nearby.mean(axis=1)))
    return out
