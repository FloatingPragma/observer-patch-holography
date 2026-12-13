"""Local rates, phase closure, independent centre readings and a common clock."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from . import mobile_clock as clock
from .affine_clock import turns

U = 10**9
R = json.loads(Path(clock.__file__).with_suffix(".json").read_text())
V = json.loads(clock.MOBILE.read_text())
H = json.loads(clock.HELD.read_text())


def test_release():
    clock.verify(clock.read(), R)
    assert R["holders"] == [1557806145, *V["holders"]]
    assert R["unit"] == H["unit"] == V["unit"] == U
    assert R["manifest"] == V["manifest"] == H["manifest"]
    assert R["layers"][0] == [7, 3, 0]
    assert [row["sweeps"] for row in R["records"]] == [0, 1, 4, 9]


def beats():
    a, b, c, d = np.array([r["lower"] for r in R["records"]]).transpose(3, 0, 1, 2) / U
    return (a - b + 1j * (d - c)) / 2


def test_receiver_and_controls():
    z = beats()
    assert abs(z).min() > 0.002018
    assert abs(z[0].imag).max() < 1e-9
    for i, row in enumerate(R["records"]):
        a, b, c, d = np.array(row["lower"]).transpose(2, 0, 1) / U
        yes = np.array(row["pure"]) / U
        background = (yes[:2, None] + yes[None, 2:]) / 2
        assert np.max(abs((a + b) / 2 - background)) < 1.1e-9
        assert np.max(abs((c + d) / 2 - background)) < 1.1e-9
        assert (np.asarray(row["held"]) == U // 2).all()
        assert (
            np.max(abs(np.array(row["copied"]) / U - background[:, :, None])) < 1.1e-9
        )
        assert (
            np.max(
                abs(z[i] - z[0] * np.exp(1j * row["sweeps"] * np.angle(z[1] / z[0])))
            )
            < 1e-8
        )
    # Three relative rates predict the weakest fourth comparison without using its increment.
    b = np.angle(z[1] / z[0])
    assert abs(b[0, 1] - (b[0, 0] + b[1, 1] - b[1, 0])) < 1e-6
    assert (
        np.max(
            abs(z[-1, 0, 1] - z[0, 0, 1] * np.exp(9j * (b[0, 0] + b[1, 1] - b[1, 0])))
        )
        < 1e-8
    )
    strong = np.min(abs(z[:2].reshape(2, 4)[:, [0, 2, 3]]))
    assert 4 * np.arcsin(np.sqrt(2) * 3e-6 / strong) < 0.003


def gaps():
    z = beats()
    b = np.angle(z[1] / z[0])
    # q_N1-q_N0 at fixed P0, q_P1-q_P0 at fixed N1.
    delta = [b[1, 0] - b[0, 0], b[1, 0] - b[1, 1]]
    costs = []
    for i, label in enumerate(("N", "P")):
        # Independent centres on copies without opening the extra contact.
        a, b0, c, d = np.array([v["shells"][0] for v in V[label][::4]]).T / U
        cross = c - (a + b0) / 2 - 1j * (d - (a + b0) / 2)
        assert min(abs(cross)) > 0.0038
        assert abs(np.angle(cross[1] / cross[0]) + delta[i]) < 5e-7
        cost = (
            sum(
                (np.sum(v["square"], 0) / 108 + np.pi / 2 * np.sum(v["odd"], 0))[:2]
                for v in V[label][:4]
            )
            / U
        )
        costs.append(cost[1] - cost[0])
    for label in ("N", "P"):
        a, b0, c, d = np.array([v["positive"] for v in H[label]["stops"]]).T / U
        cross = a - b0 + 1j * (c - d)
        delta.append(np.angle(cross[1] / cross[0]))
        low, high = H[label]["price_yes"]
        costs.append(32 * (high - low) / U)
    return np.array(costs), np.array(delta)


# Rounded central estimates in millionths. Enlarge BOTH half-widths below.
COSTS = (62105, 80949, 357200, 1023589)
ANGLES = (-233284, 511730, -227230, 902537)
ERROR = (200, 200, 100, 100)


def allowed(limit, count):
    """Enclose every gain interval in exact rational arithmetic, including reversals."""
    windows = [(-limit, limit)]
    for d, q, e in list(zip(COSTS, ANGLES, ERROR, strict=True))[:count]:
        lo, hi = 1000 * (d - e - 1), 1000 * (d + e + 1)
        low, high = 1000 * (q - 3001), 1000 * (q + 3001)
        kmax = (limit * hi + max(abs(low), abs(high))) // turns(1)[0] + 1
        ok = []
        for k in range(-kmax, kmax + 1):
            m, n = turns(k)
            edges = [Fraction(a, b) for a in (low + m, high + n) for b in (lo, hi)]
            for start, stop in windows:
                left, right = max(start, min(edges)), min(stop, max(edges))
                if left <= right:
                    ok.append((left, right))
        windows = ok
    return windows


def test_common_duration_and_angle():
    prices, phase = gaps()
    assert np.max(abs(prices * 1e6 - COSTS)) < 0.6
    assert np.max(abs(phase * 1e6 - ANGLES)) < 0.6
    assert not allowed(700, 2)
    assert not allowed(2600, 4)
    # At sufficiently many turns, measured independent gap widths admit a fit.
    for gain, winding in [(704.9, [7, 9]), (2726.2, [27, 35, 155, 444])]:
        n = len(winding)
        fit = (phase[:n] + 2 * np.pi * np.array(winding)) / gain
        assert (abs(fit - prices[:n]) < np.array(ERROR[:n]) * 1e-6).all()
