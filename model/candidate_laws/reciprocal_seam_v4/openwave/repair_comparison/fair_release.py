"""Terminal placement, with and without a supplied repeat-and-read controller."""

import json
from fractions import Fraction
from math import hypot, sin
from pathlib import Path

from ....reciprocal_seam.electric import repair_terms
from ... import source
from ...dynamics import CHARGE_THIRDS, PHASE_DENOMINATOR, RATE, Sector

OUT = Path(__file__).with_suffix(".json")


def stopped(p, pairs):
    """Two flip indicators per attempt. Keep timeouts, including pending returns."""
    if not 0 < p < 1 or pairs < 1:
        raise ValueError("Positive number of attempts and both answers required")
    r = 1 - p
    q = p * p + r * r
    pending = r * (q**pairs - r ** (2 * pairs)) / p
    return {
        "stops_swapped": (1 - q**pairs) / 2,
        "stops_original": (1 - q**pairs) / 2 - pending,
        "timeout_original": q**pairs,
        "timeout_swapped": pending,
    }


def reading(left, right, e):
    (initial,) = repair_terms(left, right, e)
    assert (initial.left, initial.right, initial.flux) == (left, right, e)
    assert not initial.collar and (left == 0) != (right == 0)
    pair = Sector(((0, 16),), {0: left, 16: right}, (e,))
    j = CHARGE_THIRDS[right] - CHARGE_THIRDS[left]
    assert pair.fluxes == ((e,), (e + j,))
    d = Fraction(j * (2 * e + j), 2 * PHASE_DENOMINATOR)
    w = hypot(RATE, d)
    p = (RATE * sin(w) / w) ** 2 if d else 0.5
    return {
        "labels": [left, right],
        "electric": [e, e + j],
        "one": p,
        "two_unread": (RATE * sin(2 * w) / w) ** 2,
        "two_with_intermediate_read": 2 * p * (1 - p),
        "unread_ceiling": (RATE / w) ** 2,
        "unread_time_mean": (RATE / w) ** 2 / 2,
        "controller_mean_visits": (3 - p) / (2 * p * (1 - p)),
        "controller_mean_electric_increment": str(d),
        "at_42": stopped(p, 21),
    }


def report():
    chart = source.check_chart()
    assert {"edge": [0, 16], "priority": 25} in chart["contacts"]
    return {
        "source": chart,
        "new_trials": [
            reading(*case) for case in ((0, 4, 0), (0, 1, 0), (0, 5, 0), (0, 1, 85))
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
