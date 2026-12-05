"""Gate 0. These tests do not fit a model and do not read a sealed file."""

from __future__ import annotations

import json
from pathlib import Path

from features.studyg import GENE_ALIASES, parse_route
from scripts.studyg_gate0 import OUT, run_gate0

ROOT = Path(__file__).resolve().parents[1]


def test_truncating_calls_go_to_b1_not_b2():
    for text in ("110_del_a", "Q269!", "Q269*", "M1I", "746_ins_t:24"):
        route = parse_route("ethA", text)
        assert route.b1, text
        assert not route.b2, text
    ambiguous = parse_route("ethA", "Q269X")
    assert ambiguous.kind == "other"
    assert not ambiguous.b1
    assert not ambiguous.b2


def test_inframe_indels_are_nonsynonymous_not_truncating():
    route = parse_route("ethA", "100_del_atg")
    assert route.kind == "inframe_indel"
    assert route.b2
    assert not route.b1


def test_etha_gene_deletions_are_truncating():
    route = parse_route("ethA", "del_0.98")
    assert route.kind == "gene_deletion"
    assert route.b1
    assert not route.b2
    assert route.position_unknown


def test_upstream_indels_are_promoter_class_and_kept():
    route = parse_route("ethA", "-38_del_at")
    assert route.kind == "upstream_indel"
    assert route.promoter_class
    assert route.position == -38
    assert not route.position_unknown
    assert not route.b1
    assert not route.b2


def test_aliases():
    assert GENE_ALIASES["mabA"] == "fabG1"
    assert GENE_ALIASES["etaA"] == "ethA"
    assert parse_route("mabA", "c-15t").gene == "fabG1"
    assert parse_route("etaA", "Q269!").gene == "ethA"


def test_gate0_on_cryptic(tmp_path):
    summary = run_gate0()
    if not summary["pass"]:
        (OUT / "GATE0_FAIL.md").write_text(
            "\n".join(
                [
                    "# Gate 0 failed",
                    "",
                    "Label: post-hoc-informed internal validation after Study F.",
                    "",
                    "No Study G model was fit.",
                    "",
                    "```json",
                    json.dumps(summary, indent=2),
                    "```",
                    "",
                ]
            )
        )
    assert summary["G0-a"]["agreement"] >= 0.99
    assert summary["G0-a"]["r_recall"] >= 0.97
    assert summary["G0-b"]["pass_sensitivity"]
    assert summary["G0-b"]["pass_specificity"]
    assert summary["G0-d"]["pass"]
    assert summary["G0-c"]["pass_counts_equal"]
    assert summary["G0-e"]["unexplained"] == 0
    assert summary["G0-e"]["gnomonicus_r_entries"] == 78
    assert summary["G0-f"]["pass"]
    entries = (OUT / "g0e_entries.csv").read_text()
    assert "inhA_c.-777C>T" in entries
    # Stage split is checked on the synthetic rows above and on the catalogue call
    # used for G0-a: deletions and upstream indels are not stage-1 resistant.
    from features.studyg import EthCatalogue

    catalogue = EthCatalogue.load(ROOT / "data" / "raw" / "who" / "web_annex_b.bin")
    for text, gene in (("del_0.98", "ethA"), ("-15_ins_a", "ethA"), ("100_del_atg", "ethA")):
        assert catalogue.stage1(parse_route(gene, text), minor=False) is False
