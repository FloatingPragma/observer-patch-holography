"""Conditional first-order relative active mass bounds. Exact algebraic controls only."""

from fractions import Fraction as F
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def bounds(first, second, a, b):
    """Each interval encloses Y at the same R. Supports are fractions of R."""
    lo, hi = map(F, first)
    low, high = map(F, second)
    a, b = F(a), F(b)
    if not (0 <= lo <= hi and 0 < low <= high and 0 <= a < 1 and 0 <= b < 1):
        raise ValueError(
            "Need ordered signals, positive denominator and strict support"
        )
    return lo * (1 - b * b) / high, hi / (low * (1 - a * a))


def signal(atoms, radius):
    """Atoms are (distance, excess weight). A signed control is allowed here."""
    r = F(radius)
    return sum(m * max(0, r - d * d / r) for d, m in atoms)


def receipt():
    controls = {
        "centre": [(0, 1)],
        "first_limit": [(F(1, 2), F(4, 3))],
        "second_limit": [(F(1, 3), F(9, 8))],
        "signed": [(0, -2), (F(1, 2), 4)],
        "outside_both": [(0, 1), (3, 1)],
    }
    rows = {}
    for label, atoms in controls.items():
        y, y2, y4, y16 = (signal(atoms, r) for r in (1, 2, 4, 16))
        rows[label] = {
            "radius_and_weight": [[str(d), str(m)] for d, m in atoms],
            "mass": str(sum(m for _, m in atoms)),
            "Y": str(y),
            "Y2": str(y2),
            "two_radius_estimate": str((2 * y2 - y) / 3),
            "held_residual": str(4 * y - 17 * y4 + 4 * y16),
        }
    return {
        "scope": "Algebraic controls only. R and gain equal one, support fractions 1/2 and 1/3.",
        "equal_signal_bounds": list(map(str, bounds((1, 1), (1, 1), F(1, 2), F(1, 3)))),
        "controls": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
