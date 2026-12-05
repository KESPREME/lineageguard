"""MIC string parsing and ECOFF interval checks.

Resistant if the MIC interval lies wholly above the ECOFF (MIC > ECOFF).
Susceptible if it lies wholly at or below the ECOFF. An interval that
contains both sides is censored. Midpoints are not imputed.
"""

from __future__ import annotations

import math
import re

_TOKEN = re.compile(r"^(<=|>=|<|>)?\s*([0-9]*\.?[0-9]+)$")


def parse_mic_interval(mic: str | None) -> tuple[float, float] | None:
    """Return (lower, upper) in mg/L. None if the string is not a MIC interval."""
    if mic is None:
        return None
    text = str(mic).strip().replace("≤", "<=").replace("≥", ">=")
    if text == "" or text.lower() in {"nan", "none", "na", "null"}:
        return None
    match = _TOKEN.match(text)
    if not match:
        return None
    op, number = match.group(1), float(match.group(2))
    if not math.isfinite(number):
        return None
    if op is None:
        return number, number
    if op == "<=":
        return float("-inf"), number
    if op == "<":
        return float("-inf"), math.nextafter(number, float("-inf"))
    if op == ">=":
        return number, float("inf")
    if op == ">":
        return math.nextafter(number, float("inf")), float("inf")
    return None


def ecoff_call(mic: str | None, ecoff: float) -> str:
    """Return 'R', 'S', 'straddle', or 'unparsed'."""
    interval = parse_mic_interval(mic)
    if interval is None:
        return "unparsed"
    lower, upper = interval
    # Wholly above the ECOFF: every value in the interval is > ECOFF.
    if lower > ecoff:
        return "R"
    # Wholly at or below the ECOFF.
    if upper <= ecoff:
        return "S"
    return "straddle"
