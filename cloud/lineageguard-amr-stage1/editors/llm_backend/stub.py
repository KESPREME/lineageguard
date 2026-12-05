"""Deterministic stand-in for the LLM editor.

This module does not connect to a network. A real backend is added only after
the Section 18 provider, snapshot id, and budget are set.
"""

from __future__ import annotations

import json


class StubBackend:
    def __init__(self, *, mode: str = "noop", fail_times: int = 0, mimic_edits: list[dict] | None = None):
        if mode not in {"noop", "mimic", "invalid_once"}:
            raise ValueError(mode)
        self.mode = mode
        self.fail_times = fail_times
        self.mimic_edits = mimic_edits or []
        self.calls = 0

    def propose_edits(self, prompt: str, *, model_cfg: dict) -> str:
        self.calls += 1
        if self.fail_times > 0:
            self.fail_times -= 1
            return "this is not json"
        if self.mode == "invalid_once":
            self.mode = "noop"
            return "this is not json"
        if self.mode == "mimic":
            return json.dumps({"edits": self.mimic_edits})
        return json.dumps({"edits": []})
