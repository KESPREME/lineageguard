from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_studye_plan_is_fixed_before_a_fit():
    plan = yaml.safe_load((ROOT / "config" / "studye.yaml").read_text(encoding="utf-8"))
    text = (ROOT / "prereg" / "StudyE_Plan.md").read_text(encoding="utf-8")
    assert plan["drug_primary"] == "EMB"
    assert plan["drugs_secondary"] == ["MXF", "LEV"]
    assert plan["targets"]["selection"] == ["L2", "L4"]
    assert plan["targets"]["confirmation"] == ["L3"]
    assert plan["primary_k"] == 50
    assert plan["models"]["eligible_to_win"] == ["ordinal_shift", "ordinal_l2sp"]
    assert "unlabelled target" in text.lower() or "Unlabelled target" in text
    for guessed in ("0.41 log", "26%", "0.0096"):
        assert guessed not in text
