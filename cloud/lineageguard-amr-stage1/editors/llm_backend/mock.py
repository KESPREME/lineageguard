"""Deterministic canned replies. They exercise the validator and the one repair."""

from __future__ import annotations


class MockBackend:
    def __init__(self, scenario: str = "valid"):
        self.scenario = scenario
        self.calls = 0

    def propose_edits(self, prompt: str, *, model_cfg: dict) -> str:
        self.calls += 1
        if self.scenario == "invalid_then_valid" and self.calls == 1:
            return "this is not json"
        if self.scenario == "invalid_json":
            return "this is not json"
        if self.scenario == "protected":
            return '{"edits":[{"block_id":"P","scale":0.5,"evidence_ids":["grade:1"],"rationale":"try"}]}'
        if self.scenario == "out_of_grid":
            return '{"edits":[{"block_id":"G3","scale":0.0,"evidence_ids":["grade:3"],"rationale":"zero"}]}'
        if self.scenario == "budget":
            return '{"edits":[' + ",".join(
                f'{{"block_id":"B{i}","scale":0.5,"evidence_ids":["x"],"rationale":"one"}}' for i in range(30)
            ) + ']}'
        return '{"edits":[{"block_id":"G4","scale":0.5,"evidence_ids":["grade:4"],"rationale":"synonymous grade 4"}]}'
