"""Optional LLM client placeholder.

The deterministic scaffold does not require an LLM. This module exists so a
future explanation layer can be added without changing the app structure.
"""

from __future__ import annotations

import os

from dotenv import load_dotenv


def llm_enabled() -> bool:
    """Return whether optional LLM features are enabled."""
    load_dotenv()
    return os.getenv("ENZYPILOT_USE_LLM", "false").lower() == "true"


def summarize_with_llm(prompt: str) -> str:
    """Placeholder for a future LLM-backed summary."""
    if not llm_enabled():
        return "LLM summaries are disabled. Using deterministic report text."

    raise NotImplementedError(
        "LLM support is intentionally not implemented in the initial scaffold."
    )
