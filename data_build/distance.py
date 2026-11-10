"""Within-lineage SNP distances and single-linkage blocks.

The protocol distance is computed from VCFs after a pinned mask. The mask
list is an open decision (config ``snp_mask.mask_list_path``). This module
implements the distance and the clustering. It does not invent distances
for isolates whose VCFs were not read.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np


def read_vcf_positions(path: Path, *, mask_intervals: list[tuple[int, int]] | None = None) -> set[int]:
    """ALT positions from a single-sample VCF. Mask intervals are 1-based inclusive."""
    positions: set[int] = set()
    intervals = mask_intervals or []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            pos = int(parts[1])
            ref, alt = parts[3], parts[4]
            if alt in {".", "N", ref}:
                continue
            if any(start <= pos <= end for start, end in intervals):
                continue
            positions.add(pos)
    return positions


def snp_distance(a: set[int], b: set[int]) -> int:
    """Symmetric difference of masked variant positions. Not a transmission call."""
    return len(a.symmetric_difference(b))


def pairwise_distances(samples: dict[str, set[int]]) -> list[tuple[str, str, int]]:
    names = sorted(samples)
    pairs: list[tuple[str, str, int]] = []
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            pairs.append((left, right, snp_distance(samples[left], samples[right])))
    return pairs


def single_linkage_blocks(
    sample_ids: list[str],
    pairs: list[tuple[str, str, int]],
    threshold: int,
) -> dict[str, str]:
    """Union samples connected by a distance <= threshold. Block ids are stable."""
    parent = {sample: sample for sample in sample_ids}

    def find(item: str) -> str:
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(left: str, right: str) -> None:
        ra, rb = find(left), find(right)
        if ra == rb:
            return
        if ra < rb:
            parent[rb] = ra
        else:
            parent[ra] = rb

    for left, right, distance in pairs:
        if left in parent and right in parent and distance <= threshold:
            union(left, right)
    roots = {sample: find(sample) for sample in sample_ids}
    members: dict[str, list[str]] = defaultdict(list)
    for sample, root in roots.items():
        members[root].append(sample)
    block_of: dict[str, str] = {}
    for index, root in enumerate(sorted(members), start=1):
        block = f"sl{threshold}:{index:06d}"
        for sample in members[root]:
            block_of[sample] = block
    return block_of


def assign_blocks_from_vcfs(
    vcf_paths: dict[str, Path],
    *,
    threshold: int = 12,
    mask_intervals: list[tuple[int, int]] | None = None,
) -> dict[str, str]:
    calls = {
        sample: read_vcf_positions(path, mask_intervals=mask_intervals)
        for sample, path in vcf_paths.items()
    }
    pairs = pairwise_distances(calls)
    return single_linkage_blocks(sorted(calls), pairs, threshold)


def distance_matrix(samples: dict[str, set[int]]) -> tuple[list[str], np.ndarray]:
    names = sorted(samples)
    n = len(names)
    matrix = np.zeros((n, n), dtype=int)
    for i, left in enumerate(names):
        for j in range(i + 1, n):
            distance = snp_distance(samples[left], samples[names[j]])
            matrix[i, j] = matrix[j, i] = distance
    return names, matrix
