"""An X charge return tests a neutral phase against a supplied reference at Y."""

import json
from math import cos, exp, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import probe_guide as guide

OUT = Path(__file__).with_suffix(".json")
X = 6  # In 123456XY order.


def launches():
    """Uniform ray plus or minus i times its orthogonal seat-2 modulation."""
    d = np.array([1 if word[1] == 4 else -1 for word in guide.WORDS])
    return (1 + 1j * d[:, None] * np.array([1, -1])) / sqrt(40)


def replay(spare):
    """Rows are appointments, holders, question off/on and launch +/-."""
    sheet = guide.registration()["1235"]
    sector, calendar, initial, positions = guide.open_guide(sheet, [3, 2], [1, spare])
    assert calendar == [[(4, 5), (3, 0), (2, 0)], [(5, 6), (2, 3)], [(3, 4), (1, 2)]]
    steps = guide.gates(sector)
    z = guide.advance(steps[0], initial @ launches())
    hit = positions[:, X : X + 1] == 1
    arms = np.column_stack((hit * z, ~hit * z))
    rates = []
    for k in range(4):
        if k:
            arms = guide.advance(steps[k % 3], arms)
        a, b = np.hsplit(arms, 2)
        off = abs(a + b) ** 2
        on = abs(a) ** 2 + abs(b) ** 2
        rates.append((positions.T == 1) @ np.column_stack((off, on)))
    return np.array(rates).reshape(4, 8, 2, 2)


def prediction():
    """Difference of the + and - rates at X on write four with Y vacant, no check."""
    g, chi = pi / 4, 1 / 108
    w = hypot(g, chi / 2)
    p = (g * sin(w) / w) ** 2
    return 3 / 5 * p * (1 - p) ** 2 * (cos(3 * chi) + sin(3 * chi))


def receipt():
    zero, four = replay(0), replay(4)
    rows = {}
    for key, rates in (("vacant", zero), ("upper", four), ("fair", (zero + four) / 2)):
        off, on = rates[-1, X]
        rows[key] = {
            "off_plus_minus": off.tolist(),
            "on_plus_minus": on.tolist(),
            "off_difference": float(off[0] - off[1]),
        }
    return {
        "X_Y": [guide.registration()["1235"][1][i, 0][0] for i in (3, 2)],
        "write_4_X": rows,
        "predicted_vacant_difference": prediction(),
        "failure_bound_32768_each_at_014": 24 * exp(-2 * 32768 * 0.014**2),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
