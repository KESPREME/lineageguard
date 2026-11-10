"""Local Phi-4-mini. It loads only files whose SHA-256 matches the pin.

Stage 3 calls it on synthetic packs only. A pack row with a sealed marker,
a target marker, or a lineage name is refused before any token is generated.
"""

from __future__ import annotations

import hashlib
import os
import time
from pathlib import Path

from editors.llm_backend.guard import install_network_guard

PINNED = {
    "model-00001-of-00002.safetensors": "bc703090b63eda16f639fa4de7ac54635c23105ab1da2f6ec4d3403151d38ee6",
    "model-00002-of-00002.safetensors": "7ff79b9d2d31076bac2663393451f6530f4fc8ca49b09002116c92c373dba983",
    "tokenizer.json": "382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea",
}
REVISION = "cfbefacb99257ffa30c83adab238a50856ac3083"
BANNED_MARKERS = ("SEALED", "TARGET", "held_out", "L1", "L2", "L3", "L4", "L5", "L6", "L7", "Beijing", "lineage")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_local_dir(directory: Path) -> dict[str, str]:
    hashes = {}
    for name, expected in PINNED.items():
        path = directory / name
        if not path.is_file():
            raise FileNotFoundError(f"Pinned file is missing: {name}")
        observed = sha256_file(path)
        if observed != expected:
            raise RuntimeError(f"SHA-256 mismatch for {name}")
        hashes[name] = observed
    for path in sorted(directory.iterdir()):
        if path.is_file() and path.name not in hashes:
            hashes[path.name] = sha256_file(path)
    return hashes


def assert_pack_is_synthetic(pack: list[dict]) -> None:
    for row in pack:
        if row.get("sealed") or row.get("target") or row.get("synthetic") is not True:
            raise RuntimeError("LocalHFBackend refuses a pack that is not marked synthetic.")
        blob = " ".join(str(value) for value in row.values())
        for marker in BANNED_MARKERS:
            if marker in blob:
                raise RuntimeError(f"LocalHFBackend refuses a pack containing {marker}.")


class LocalHFBackend:
    def __init__(self, directory: Path):
        install_network_guard()
        self.directory = Path(directory)
        self.file_hashes = verify_local_dir(self.directory)
        self._model = None
        self._tokenizer = None

    def _load(self):
        if self._model is not None:
            return
        import torch
        from transformers import AutoModelForCausalLM, AutoTokenizer

        torch.manual_seed(20261111)
        try:
            torch.use_deterministic_algorithms(True)
        except Exception:
            # Some CPU kernels have no deterministic implementation. The seed still stands.
            pass
        torch.set_num_threads(int(os.environ.get("LINEAGEGUARD_THREADS", "4")))
        self._tokenizer = AutoTokenizer.from_pretrained(self.directory, local_files_only=True, trust_remote_code=False)
        self._model = AutoModelForCausalLM.from_pretrained(
            self.directory, local_files_only=True, trust_remote_code=False, dtype="auto"
        )
        self._model.eval()

    def propose_edits(self, prompt: str, *, model_cfg: dict) -> str:
        if model_cfg.get("synthetic") is not True:
            raise RuntimeError("LocalHFBackend refuses a call that is not marked synthetic.")
        install_network_guard()
        self._load()
        import torch

        started = time.perf_counter()
        cpu_started = time.process_time()
        messages = [
            {"role": "system", "content": model_cfg.get("system", "")},
            {"role": "user", "content": prompt},
        ]
        encoded = self._tokenizer.apply_chat_template(messages, return_tensors="pt", add_generation_prompt=True)
        input_tokens = int(encoded.shape[-1])
        with torch.no_grad():
            output = self._model.generate(
                encoded,
                do_sample=False,
                max_new_tokens=int(model_cfg.get("max_new_tokens", 1536)),
            )
        new_tokens = int(output.shape[-1] - input_tokens)
        text = self._tokenizer.decode(output[0, input_tokens:], skip_special_tokens=True)
        record = {
            "prompt_sha256": hashlib.sha256(prompt.encode()).hexdigest(),
            "response_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "input_tokens": input_tokens,
            "new_tokens": new_tokens,
            "wall_seconds": time.perf_counter() - started,
            "cpu_seconds": time.process_time() - cpu_started,
            "threads": int(os.environ.get("LINEAGEGUARD_THREADS", "4")),
            "file_hashes": self.file_hashes,
        }
        self.last_record = record
        return text
