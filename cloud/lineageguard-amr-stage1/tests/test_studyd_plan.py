"""The Study D target list matches the Stage 6 file and was fixed before a fit."""

from __future__ import annotations

import json
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_studyd_targets_match_the_stage6_file():
    plan = yaml.safe_load((ROOT / "config" / "studyd.yaml").read_text(encoding="utf-8"))
    emb = json.loads((ROOT / "outputs" / "stage6" / "by_drug" / "EMB.json").read_text(encoding="utf-8"))
    gates = json.loads((ROOT / "outputs" / "stage6" / "gates.json").read_text(encoding="utf-8"))
    assert gates["carried_forward"] == ["EMB"]
    assert plan["drug"] == "EMB"
    assert plan["delta"] == 0.005
    assert plan["primary_k"] == 50
    assert plan["evaluation_seeds"] == 20

    def clears(row: dict) -> bool:
        return row["ceiling_gain"] >= 0.005 and (
            row["attenuation_h_oracle"] >= 0.005 or row["ssx_gain"] >= 0.005
        )

    confirmatory = {(row["fold"], row["lineage"]) for row in plan["confirmatory_targets"]}
    descriptive = {(row["fold"], row["lineage"]) for row in plan["descriptive_targets"]["rows"]}
    expected_c = set()
    expected_d = set()
    for target in emb["targets"]:
        if not clears(target):
            assert (target["fold"], target["lineage"]) not in confirmatory | descriptive
            continue
        pair = (str(target["fold"]).removeprefix("fold_"), target["lineage"])
        if target["l1_non_confirmatory"]:
            expected_d.add(pair)
        else:
            expected_c.add(pair)
    assert confirmatory == expected_c
    assert descriptive == expected_d
    assert "L1" not in {lineage for _fold, lineage in confirmatory}
