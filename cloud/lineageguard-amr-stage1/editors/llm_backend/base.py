from __future__ import annotations

from typing import Protocol


class EditBackend(Protocol):
    def propose_edits(self, prompt: str, *, model_cfg: dict) -> str:
        """Return a JSON string. Implementations must not be called against a live API in Stage 1."""
