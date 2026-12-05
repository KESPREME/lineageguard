"""Mask construction and the custodian guard. Distances themselves are in C."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from data_build.masks import drug_resistance_intervals, parse_bed, pe_ppe_and_repeats, union_intervals
from features.alleles import Locus

ROOT = Path(__file__).resolve().parents[1]


def test_drug_loci_include_the_inha_upstream_window():
    loci = {"inhA": Locus("inhA", 1674202, 1675011, "+"), "katG": Locus("katG", 2153889, 2156111, "-")}
    intervals = drug_resistance_intervals(loci)
    # 0-based half-open. inhA upstream 812 bp starts at 1674202-1-812.
    assert (1674202 - 1 - 812, 1674202 - 1) in intervals or any(
        start <= 1674202 - 1 - 812 and end >= 1674202 - 1 for start, end in intervals
    )


def test_marin_bed_parses_and_pe_ppe_is_nonempty():
    bed = parse_bed(ROOT / "masks" / "marin-rlc.bed")
    assert len(bed) > 100
    assert all(start < end for start, end in bed)
    pe = pe_ppe_and_repeats(ROOT / "data" / "raw" / "reference" / "AL123456.3.ft")
    assert len(pe) > 50
    assert union_intervals(bed, pe)


def test_feasibility_script_does_not_run():
    script = ROOT / "data_build" / "custodian" / "resistant_block_feasibility.py"
    result = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
    assert result.returncode != 0
    assert "Not run" in result.stderr + result.stdout
