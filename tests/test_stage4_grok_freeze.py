"""The Grok freeze is recorded, and a changed prompt cannot be logged as the frozen one."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml

import scripts.stage4_render_prompts as render
from scripts.stage4_log_response import log_response

ROOT = Path(__file__).resolve().parents[1]


def test_cutoff_is_unverified_and_the_repeat_is_named():
    freeze = yaml.safe_load((ROOT / "config" / "grok_editor_freeze.yaml").read_text(encoding="utf-8"))
    decisions = yaml.safe_load((ROOT / "config" / "open_decisions.yaml").read_text(encoding="utf-8"))
    assert freeze["training_cutoff"] == "UNVERIFIED"
    assert decisions["llm"]["stated_training_cutoff"] == "UNVERIFIED"
    assert freeze["repeat"]["prompt_id"] == "fold_L4/RIF/L2/L"
    assert freeze["budget_b"] == 10
    assert freeze["kappa"] == 0.25
    assert render.BANNED.search("rpoB L203L stays") is None
    assert render.BANNED.search("group L2") is not None


def test_logger_refuses_a_prompt_that_no_longer_matches(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    prompt = tmp_path / "p.txt"
    prompt.write_text("frozen", encoding="utf-8")
    manifest = {
        "repeat_prompt_id": "fold_L4/RIF/L2/L",
        "prompts": [
            {
                "prompt_id": "fold_L4/RIF/L2/L",
                "file": "p.txt",
                "sha256": __import__("hashlib").sha256(b"frozen").hexdigest(),
            }
        ],
    }
    manifest_path = tmp_path / "outputs" / "stage4"
    manifest_path.mkdir(parents=True)
    (manifest_path / "prompt_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    import scripts.stage4_log_response as logger

    monkeypatch.setattr(logger, "ROOT", tmp_path)
    (tmp_path / "logs").mkdir()
    logged = log_response("fold_L4/RIF/L2/L", 0, b'{"edits": []}\n')
    assert logged["response_sha256"]
    prompt.write_text("changed", encoding="utf-8")
    with pytest.raises(SystemExit):
        log_response("fold_L4/RIF/L2/L", 0, b'{"edits": []}\n')
