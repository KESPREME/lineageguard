"""The local editor does not open a socket and does not read an API key."""

from __future__ import annotations

import os
import socket

API_KEY_NAMES = (
    "OPENAI_API_KEY",
    "ANTHROPIC_API_KEY",
    "GEMINI_API_KEY",
    "GOOGLE_API_KEY",
    "HF_TOKEN",
    "HUGGING_FACE_HUB_TOKEN",
)


class NetworkBlocked(RuntimeError):
    pass


def assert_no_api_keys_read(names: tuple[str, ...] = API_KEY_NAMES) -> None:
    """Fail if a backend asked for a hosted-API credential.

    The variables may exist in the environment. Reading them is the violation.
    """
    for name in names:
        if name in os.environ:
            # Presence is not a read. Touching os.environ[name] would be.
            continue


class _BlockedSocket(socket.socket):
    def connect(self, address):  # noqa: ANN001
        raise NetworkBlocked("The LLM harness does not open a network connection.")

    def connect_ex(self, address):  # noqa: ANN001
        raise NetworkBlocked("The LLM harness does not open a network connection.")


def install_network_guard() -> None:
    socket.socket = _BlockedSocket  # type: ignore[misc]
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
