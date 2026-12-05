"""LLM editor interface: schema check, one repair, cache, median of N runs.

Stage 1 calls only StubBackend. ``propose_edits`` on a stub does not use the
network. The prompt files are hashed with the pack.
"""

from __future__ import annotations

import json
from pathlib import Path

from core.hashing import sha256_json
from editors.aggregate import aggregate_runs, budget_clip
from editors.contract import SCALES
from editors.llm_backend.stub import StubBackend
from features.whitelist import assert_names_allowed, pack_key_names

MAX_WORDS = 40


def render_prompt(task_template: str, *, drug: str, budget_b: int, kappa: float, pack: list[dict]) -> str:
    assert_names_allowed(pack_key_names(pack), where="prompt pack")
    return task_template.format(
        drug=drug,
        budget_b=budget_b,
        kappa=kappa,
        pack_json=json.dumps(pack, sort_keys=True),
    )


def _word_count(text: str) -> int:
    return len(str(text).split())


def parse_edit_json(raw: str) -> tuple[list[dict] | None, str | None]:
    try:
        payload = json.loads(raw)
    except json.JSONDecodeError as exc:
        return None, f"invalid_json:{exc.msg}"
    if not isinstance(payload, dict) or "edits" not in payload:
        return None, "missing_edits"
    edits = payload["edits"]
    if not isinstance(edits, list):
        return None, "edits_not_list"
    cleaned = []
    for item in edits:
        if not isinstance(item, dict) or "block_id" not in item:
            return None, "edit_missing_block_id"
        if item.get("abstain") is True:
            cleaned.append({"block_id": str(item["block_id"]), "abstain": True})
            continue
        scale = item.get("scale")
        try:
            scale = float(scale)
        except (TypeError, ValueError):
            return None, "bad_scale"
        if scale not in SCALES:
            return None, "scale_not_in_grid"
        rationale = str(item.get("rationale", ""))
        if _word_count(rationale) > MAX_WORDS:
            return None, "rationale_too_long"
        evidence = item.get("evidence_ids", [])
        if not isinstance(evidence, list):
            return None, "evidence_ids_not_list"
        cleaned.append(
            {
                "block_id": str(item["block_id"]),
                "scale": scale,
                "evidence_ids": [str(value) for value in evidence],
                "rationale": rationale,
            }
        )
    return cleaned, None


def run_llm_editor(
    *,
    task_template: str,
    drug: str,
    pack: list[dict],
    budget_b: int,
    kappa: float,
    backend: StubBackend | None = None,
    n_runs: int = 5,
    beta_abs_by_block: dict[str, float] | None = None,
    cache_dir: Path | None = None,
    model_cfg: dict | None = None,
) -> dict:
    backend = backend or StubBackend(mode="noop")
    model_cfg = model_cfg or {"backend": "stub", "snapshot_id": None, "temperature": 0}
    prompt = render_prompt(task_template, drug=drug, budget_b=budget_b, kappa=kappa, pack=pack)
    prompt_hash = sha256_json({"prompt": prompt, "model": model_cfg, "n_runs": n_runs})
    runs = []
    raw_outputs = []
    repairs = 0
    for run_index in range(n_runs):
        cache_key = sha256_json({"prompt_hash": prompt_hash, "run": run_index, "mode": getattr(backend, "mode", "")})
        cached = _cache_get(cache_dir, cache_key)
        if cached is None:
            raw = backend.propose_edits(prompt, model_cfg=model_cfg)
            parsed, error = parse_edit_json(raw)
            if parsed is None:
                repairs += 1
                repair_prompt = prompt + f"\nValidator error: {error}. Return JSON only."
                raw = backend.propose_edits(repair_prompt, model_cfg=model_cfg)
                parsed, error = parse_edit_json(raw)
                if parsed is None:
                    parsed = []
                    raw = json.dumps({"edits": [], "fallback": "noop", "error": error})
            _cache_put(cache_dir, cache_key, raw)
        else:
            raw = cached
            parsed, error = parse_edit_json(raw)
            if parsed is None:
                parsed = []
        runs.append(parsed)
        raw_outputs.append(raw)
    aggregated = aggregate_runs(runs)
    clipped = budget_clip(aggregated, beta_abs_by_block or {}, budget_b=budget_b)
    return {
        "prompt_hash": prompt_hash,
        "n_runs": n_runs,
        "repairs": repairs,
        "runs": runs,
        "raw_outputs": raw_outputs,
        "aggregated": clipped,
        "model_cfg": model_cfg,
        "backend": "stub",
    }


def _cache_get(cache_dir: Path | None, key: str) -> str | None:
    if cache_dir is None:
        return None
    path = cache_dir / f"{key}.json"
    if not path.exists():
        return None
    return path.read_text(encoding="utf-8")


def _cache_put(cache_dir: Path | None, key: str, raw: str) -> None:
    if cache_dir is None:
        return
    cache_dir.mkdir(parents=True, exist_ok=True)
    (cache_dir / f"{key}.json").write_text(raw, encoding="utf-8")
