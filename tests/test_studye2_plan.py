from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_studye2_plan_is_fixed_before_a_fit():
    plan = yaml.safe_load((ROOT / "config" / "studye2.yaml").read_text(encoding="utf-8"))
    text = (ROOT / "prereg" / "StudyE2_Plan.md").read_text(encoding="utf-8")
    assert plan["drug_primary"] == "EMB"
    assert plan["drugs_secondary"] == ["MXF", "LEV"]
    assert plan["targets"]["selection"] == ["L2", "L4"]
    assert plan["targets"]["descriptive_already_seen"] == ["L3"]
    assert plan["l3"]["label"] == "already seen in Study E, not a clean confirmation"
    assert plan["primary_k"] == 50
    assert plan["arms"]["baselines"] == ["A1", "A2", "A3", "pooled", "k_only"]
    assert plan["arms"]["candidates"] == ["A4", "ppo", "ecoff_weighted"]
    assert plan["noninferiority_margin_brier"] == 0.005
    assert plan["triage"]["alpha"] == 0.05
    assert plan["triage"]["beta"] == 0.05
    assert plan["sealed_run"]["execute"] is False
    assert "all resistant isolates" in text
    assert "already seen in Study E, not a clean confirmation" in text
    for guessed in ("80%", "90%", "will outperform", "43%"):
        assert guessed not in text
