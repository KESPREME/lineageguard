"""The Study F plan is frozen before any fit."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_studyf_plan_locks_the_design():
    plan = yaml.safe_load((ROOT / "config" / "studyf.yaml").read_text(encoding="utf-8"))
    text = (ROOT / "prereg" / "StudyF_Plan.md").read_text(encoding="utf-8")
    assert plan["drugs"]["primary"] == "ETH"
    assert plan["drugs"]["co_primary"] == "CFZ"
    assert plan["drugs"]["descriptive_joint"] == "BDQ"
    assert plan["training"]["primary"] == "binary_phenotype"
    assert plan["ladder"]["distance_term"] == "dropped"
    assert plan["ladder"]["primary_family"] == "logistic"
    assert "katG" in plan["genes"]["forbidden"]
    assert plan["margins"]["delta_sensitivity"] == 0.03
    assert plan["margins"]["delta_auroc"] == 0.02
    assert plan["margins"]["delta_auprc"] == 0.02
    assert plan["sealed_run"]["execute"] is False
    assert "binary phenotype" in text
    assert "already seen" in text
    assert "leaky" in text
    for banned in ("5 pp", "+8 pp", "LB >= +2.5", "will outperform"):
        assert banned not in text
