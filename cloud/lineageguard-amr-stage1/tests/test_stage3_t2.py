"""Coordinate derivation. These cases are the positions already used in the WHO join."""

from __future__ import annotations

from features.alleles import Locus
from data_build.variant_positions import derived_genome_position


def test_known_coordinates():
    rpob = Locus("rpoB", 759807, 763325, "+")
    fabg = Locus("fabG1", 1673440, 1674183, "+")
    katg = Locus("katG", 2153889, 2156111, "-")
    assert derived_genome_position(rpob, 450, 1) == 761155
    assert derived_genome_position(fabg, -15, None) == 1673425
    assert derived_genome_position(katg, 315, 1) == 2155168
    # fabG1 codon 203, third base, is the grade-1 L203L allele.
    assert derived_genome_position(fabg, 203, 2) == 1674048
    assert derived_genome_position(fabg, 203, 0) == 1674046
