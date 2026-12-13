"""One finite horizon response and two independent pulse comparisons."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, asin, pi, sqrt
from pathlib import Path

import numpy as np

from ..record_ball.delivery import read as link

HERE = Path(__file__).resolve().parent
ball = link.ball
STATIONS = Q(3, 7), Q(1, 2), Q(5, 7)
BIAS = Q(1, 4)


def coefficient(x):
    return 1 / (x * (1 - x**2))


def infer_mass(x1, x2, f1, f2):
    """m=μ/R from two squared ratios to blank, free common gain."""
    c1, c2 = coefficient(x1), coefficient(x2)
    if c1 == c2 or min(f1, f2) <= 0:
        raise ValueError("Two distinct coefficients and positive rates needed")
    slope = (f2 - f1) / (c1 - c2)
    gain = f1 + c1 * slope
    if not 0 <= slope < gain or 27 * slope**2 >= 4 * gain**2:
        raise ValueError("No positive subcritical exterior or empty control")
    return slope / (2 * gain), gain


def horizon(m):
    """Bracket the outer root y of y−y³=2m using static x=1/2."""
    lo, hi = Q(1, 2), Q(1)
    assert lo - lo**3 > 2 * m >= 0
    for i in range(72):
        mid = (lo + hi) / 2
        if mid - mid**3 > 2 * m:
            lo = mid
        else:
            hi = mid
    return lo, hi


def loss(bias):
    """Bounds on H(1/2)−H((1+bias)/2) by positive terms."""
    z = bias**2
    assert z < 1
    value = sum(z**n / (2 * n * (2 * n - 1)) for n in range(1, 17))
    return value, value + z**17 / (34 * 33 * (1 - z))


def trial(x, t, orientation, first):
    """Keep both outcomes, use the same first hand on each group."""
    assert 0 <= t < 1
    ref = ball.twin(ball.opening(pi / 2), n=1)[0]
    g = ball.opening(acos(float(x)))
    baseline = ball.calibrated(g, ref)
    branches = link.convert(g, 2 * asin(float(t)), orientation, 3)
    weights = {}
    hands = {}
    home = np.zeros((2, 2), dtype=complex)
    for (_, _, flux), matrix in branches.items():
        weight = np.linalg.norm(matrix) ** 2
        if weight < 1e-24:
            continue
        assert flux in (-1, 3) and flux not in weights
        home += ball.marginal(matrix)
        weights[flux] = weight
        hands[flux] = ball.calibrated(matrix / sqrt(weight), ref)
    np.testing.assert_allclose(ball.signs(home), [0, 0, float(x)], rtol=0, atol=1e-12)
    p = (1 + orientation * x * t) / 2
    assert abs(weights[-1] - p) < 1e-12 and abs(weights[3] - (1 - p)) < 1e-12
    mean = sum(weights[f] * hands[f] for f in weights)
    expected = 1 - t**2
    assert abs(baseline**2 - (1 - x**2)) < 1e-12
    assert abs((mean / baseline) ** 2 - expected) < 1e-12
    return dict(
        sin_half_exposure=str(t),
        pulse=str(p),
        first_electric_mean=str(first * p),
        hands_quiet_then_live=[ball.rounded(hands[f]) for f in (3, -1)],
        mean_hand=ball.rounded(mean),
        fractional_squared_hand=str(expected),
    )


def pointed(x, first):
    return dict(
        x=str(x),
        coefficient=str(coefficient(x)),
        blank=trial(x, Q(0), 1, first),
        signal=trial(x, BIAS / x, 1, first),
        reverse=trial(x, BIAS / x, -1, first),
        common_exposure=trial(x, Q(1, 2), 1, first),
    )


def read():
    src = link.panel(None)
    path = link.HERE / "record.json"
    saved = json.loads(path.read_bytes())
    assert all(saved[k] == v for k, v in src.items())
    assert src["release"] == "20261203-electric-seams-v1"
    first = Q(src["pulse_minus_blank"][1][0])
    assert first == Q(4, 9)
    rows = [pointed(x, first) for x in STATIONS]
    assert (
        float(Q(rows[1]["signal"]["pulse"]))
        == saved["visits"][0]["trials"][0]["pulse"]["emitted"]
    )
    a, b, c = STATIONS
    fa, fb, fc = [Q(v["signal"]["fractional_squared_hand"]) for v in rows]
    m, gain = infer_mass(a, b, fa, fb)
    assert coefficient(a) == coefficient(c)
    y0, y1 = horizon(m)
    d0, d1 = loss(BIAS)
    s0, s1 = d0 / (1 - y0**2), d1 / (1 - y1**2)
    assert Q(1, 2) < y0 < y1 < 1 and 0 < s1 - s0 < Q(1, 10**17)
    slope = (coefficient(a) - coefficient(b)) / (1 / a**2 - 1 / b**2)
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        delivery_sha256=sha256(path.read_bytes()).hexdigest(),
        sites=src["sites"],
        converter=src["source"],
        readings=rows,
        first_two_only=dict(
            inferred_mass_ratio=str(m),
            squared_gain=str(gain),
            outer_radius_ratio=ball.rounded(float(y0)),
            bit_loss_nats=ball.rounded(float(d0)),
            apparent_entropy_nats=ball.rounded(float(s0)),
            weak_apparent_entropy_nats=str(slope / 2),
        ),
        held_out_check=dict(
            predicted_fractional_squared_hand=str(gain * (1 - 2 * coefficient(c) * m)),
            observed=str(fc),
            discrepancy=str(fc - fa),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
