"""Hash a Grok response against the frozen prompt. Refuses a prompt-hash mismatch.

The response file is read as bytes and stored verbatim. This script does not
score and does not open a sealed file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _sha_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def log_response(prompt_id: str, run_index: int, response: bytes) -> dict:
    manifest = json.loads((ROOT / "outputs" / "stage4" / "prompt_manifest.json").read_text(encoding="utf-8"))
    row = next(item for item in manifest["prompts"] if item["prompt_id"] == prompt_id)
    prompt_path = ROOT / row["file"]
    observed = _sha_bytes(prompt_path.read_bytes())
    if observed != row["sha256"]:
        raise SystemExit(f"Refusing: {prompt_id} no longer matches the frozen hash.")
    if run_index != 0 and not (prompt_id == manifest["repeat_prompt_id"] and run_index == 1):
        raise SystemExit("Refusing: only run 0, and run 1 of the pre-declared repeat, are allowed.")
    record = {
        "prompt_id": prompt_id,
        "run_index": run_index,
        "prompt_sha256": observed,
        "response": response.decode("utf-8"),
        "response_sha256": _sha_bytes(response),
        "editor": "Grok 4.7",
        "training_cutoff": "UNVERIFIED",
    }
    log_dir = ROOT / "logs" / "llm_calls"
    log_dir.mkdir(parents=True, exist_ok=True)
    name = prompt_id.replace("/", "__") + f"__run{run_index}.json"
    (log_dir / name).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    out_dir = ROOT / "outputs" / "stage4" / "grok_responses"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / name).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return {"file": f"logs/llm_calls/{name}", "response_sha256": record["response_sha256"]}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--id", required=True)
    parser.add_argument("--run", type=int, required=True)
    parser.add_argument("--response-file", required=True)
    args = parser.parse_args()
    payload = Path(args.response_file).read_bytes()
    print(json.dumps(log_response(args.id, args.run, payload)))


if __name__ == "__main__":
    main()
