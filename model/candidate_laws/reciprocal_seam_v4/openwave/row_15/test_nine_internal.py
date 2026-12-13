"""Verify the two clocks, held charge predictions and bounded turn search."""

import json
from itertools import product
from math import asin, pi
from pathlib import Path

import numpy as np

from . import nine_internal as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def calibration(row):
    d = 32 * np.diff(row["price_yes"])[0] / DOC["unit"]
    a, b, _ = row["stops"]
    q = np.angle(m.signal(b["positive"]) / m.signal(a["positive"]))
    return d, q


def test_replay_and_held_site():
    m.verify(m.read(), DOC)
    assert DOC["sweeps"] == [0, 1, 13]
    for key in ("N", "P"):
        row = DOC[key]
        d, q = calibration(row)
        start = row["stops"][0]
        assert abs(m.signal(start["positive"])) / DOC["unit"] > 0.263
        for n, panel in zip(DOC["sweeps"], row["stops"], strict=True):
            for label in ("positive", "lower"):
                y = np.array(start[label]) / DOC["unit"]
                z = m.signal(y)
                avg = (y[0] + y[1]) / 2
                assert abs(z) / 2 < 0.143
                if label == "lower":
                    assert 0.08 < abs(z) / 2 < 0.088
                expected = avg + np.real(np.conj(m.PHASES) * z * np.exp(1j * n * q)) / 2
                actual = np.array(panel[label]) / DOC["unit"]
                np.testing.assert_allclose(actual, expected, atol=1e-8, rtol=0)
                # Each pure line is stationary. The incoherent mixture lacks both quadratures.
                assert panel[label + "_single"] == start[label + "_single"]
                assert abs(np.mean(panel[label + "_single"]) / DOC["unit"] - avg) < 2e-9
        assert (
            abs(
                m.signal(start["positive"])
                / DOC["unit"]
                * (np.exp(1j * d) - np.exp(1j * q))
            )
            > 0.031
        )


def test_errors_and_clock_obstruction():
    eps = 1e-5
    eq = 0.00022
    assert 2 * asin(2 * np.sqrt(2) * eps / 0.263) < eq
    assert (2 + np.sqrt(2)) * eps + 0.088 * 13 * eq + 1e-8 < 0.00029
    assert 2 * 32 * 1e-6 < 0.0001
    (a, x), (b, y) = map(calibration, (DOC["N"], DOC["P"]))
    assert x < 0 < y
    for d, q, k in [(a, x, 12), (b, y, 34)]:
        assert (k + 1) * 2 * pi > 200 * d + abs(q) + 0.04
    # Round each port angle and 2π to billionths. Allow a full unit
    # per coefficient and turn for these roundings before division.
    unit = 10**9
    aa, bb, xx, yy, turn = [round(unit * t) for t in (a, b, x, y, 2 * pi)]
    assert aa == 357200224 and bb == 1023588608
    assert (xx, yy, turn) == (-227229537, 902537011, 6283185307)
    residual, i, j = min(
        (
            abs(bb * (xx + i * turn) - aa * (yy + j * turn))
            - bb * (1 + abs(i))
            - aa * (1 + abs(j)),
            i,
            j,
        )
        for i, j in product(range(-12, 13), range(-34, 35))
    )
    assert (i, j) == (-2, -6)
    assert residual > 35_024_000 * (aa + bb)
    assert 0.035024 - 200 * 0.0001 - eq > 0.0148
    # A larger clock factor can pass if the duration gaps move within the allowance.
    assert abs((x + 13 * 2 * pi) / 228.01 - a) < 0.0001
    assert abs((y + 37 * 2 * pi) / 228.01 - b) < 0.0001
