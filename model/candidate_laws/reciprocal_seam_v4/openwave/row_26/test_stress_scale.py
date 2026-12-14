"""Bound the scale mismatch without optimizing on rounded measurements."""

import json
from fractions import Fraction as F
import numpy as np
from . import stress_scale as m
from .history_check import compare


def test_held_regions():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        (
            "observed",
            "per_unit",
            "contact",
            "entropy_product",
            "best_ratio",
            "minimum_error",
            "sign_budget",
            "required_entropy_drop",
        ),
    )
    x, y = (data["contrasts_with_U"][key] for key in "XY")
    scale = data["unit"]
    assert (x["Q"] - y["Q"]) == (x["S"] - y["S"]) == scale
    assert x["contact"] == y["contact"]
    assert data["physical_tick"] is None
    c = data["entropy_product"] / scale
    for row in data["contrasts_with_U"].values():
        assert abs(c * np.array(row["per_unit"]) - row["observed"]).max() < 40
    assert np.array_equal(m.st.r.tickets().sum(axis=1), [18, 90, 190])


def test_interval_and_single_sign_ceiling():
    # Deliberately widen the reference bracket and pi.
    lo, hi = F("3.14159"), F("3.14160")
    sl, sh = F(".5500"), F(".5501")
    assert sl < m.st.r.f.st.src.o.patch.prepare()[0] < sh
    c, d = 3 * sl / (95 * hi), 3 * sh / (95 * lo)
    assert lo / (8 * d) > 71 and hi / (8 * c) < 72
    # Opposite residual crossing, 13*C - pi*z - 5*C*z*z = 0.
    a, b = F(".02286"), F(".02289")
    assert 13 * c - hi * a - 5 * c * a * a > 0 and 13 * d - lo * b - 5 * d * b * b < 0
    assert c * (1 / b - b) / 2 > F(".1206")


def test_history_alphabet():
    from math import factorial

    # Positive exponential series with a geometric upper tail for the reference.
    def lower(x, n):
        return sum(x**k / factorial(k) for k in range(n + 1))

    x = F(".5501")
    upper = lower(x, 12) + x**13 / factorial(13) / (1 - x / 14)
    h = F("8.746")
    assert 95 * F("3.14159") ** 2 / (24 * (1 + 2 * upper)) > h
    assert 1 + h * lower(1 + h, 50) > 149432 > 3**10
    data = json.loads(m.OUT.read_bytes())
    assert data["minimum_alphabet"] == 149468
    # Sharp classical construction on either side of the nominal real threshold.
    loss = data["required_entropy_drop"] / data["unit"]
    peak = 1 / (1 + loss)
    for count, ok in [(149467, False), (149468, True)]:
        drop = (1 - peak) * np.log((count - 1) * peak / (1 - peak))
        assert bool(drop > loss) == ok
