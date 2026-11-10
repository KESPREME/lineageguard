"""Planning calculation from the Role 4 note. Not a power claim for θ."""

from __future__ import annotations

import math

Z_95 = 1.95996398454


def planning_n(prevalence: float, halfwidth: float, *, z: float = Z_95) -> int:
    return math.ceil((z ** 2) * prevalence * (1.0 - prevalence) / (halfwidth ** 2))
