from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from core.hashing import sha256_file, sha256_json

ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / "config"


def load_yaml(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def study_config(path: Path | None = None) -> dict[str, Any]:
    return load_yaml(path or (CONFIG_DIR / "study.yaml"))


def open_decisions(path: Path | None = None) -> dict[str, Any]:
    return load_yaml(path or (CONFIG_DIR / "open_decisions.yaml"))


def config_hashes() -> dict[str, str]:
    files = {
        "study": CONFIG_DIR / "study.yaml",
        "open_decisions": CONFIG_DIR / "open_decisions.yaml",
        "gene_classes": CONFIG_DIR / "gene_classes.yaml",
        "prompt_system": CONFIG_DIR / "prompts" / "system.txt",
        "prompt_task": CONFIG_DIR / "prompts" / "task_template.txt",
        "prompt_exemplars": CONFIG_DIR / "prompts" / "exemplars_synthetic.json",
    }
    return {name: sha256_file(path) for name, path in files.items()}


def bundle_hash() -> str:
    return sha256_json(config_hashes())
