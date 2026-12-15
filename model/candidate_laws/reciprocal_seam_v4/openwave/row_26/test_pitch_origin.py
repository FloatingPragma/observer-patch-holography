"""Integer translations, two fixed impulse settings and prospective angular controls."""

import json
from math import cos, pi, sin, sqrt

import numpy as np
import pytest

from ...runner import check
from . import pitch_origin as p

DATA = json.loads(p.OUT.read_bytes())
SOURCE = json.loads(p.wave.OUT.read_bytes())


def settings(f):
    return [m for m in SOURCE["runs"] if m["f"] == f]


def test_common_impulse_and_alias():
    check(p.report(), DATA)
    assert DATA["physical_offset"] is DATA["measured_bearings"] is None
    for row in DATA["runs"]:
        assert abs(row["gradient"] - 1 / 18) < 1e-13
        for m, read in zip(settings(row["f"]), row["trials"], strict=True):
            k = m["k"]
            for sign, ports in zip((1, -1), read["ports"], strict=True):
                for n, raw in enumerate(ports, 1):
                    x = sign * k - n / 18
                    np.testing.assert_allclose(
                        raw, [(1 + cos(x)) / 5, (1 + sin(x)) / 5], rtol=0, atol=2e-13
                    )
                    cells = np.arange(-2, 3)
                    # Same vector, including relative phase when both signs are present.
                    np.testing.assert_allclose(
                        np.exp(1j * (pi + x) * cells),
                        np.exp(1j * (sign * (pi + k) - n / 18) * cells),
                        rtol=0,
                        atol=2e-14,
                    )
            np.testing.assert_allclose(read["half_split"], k, rtol=0, atol=1e-13)
            np.testing.assert_allclose(
                read["common"], [-1 / 18, -1 / 9], rtol=0, atol=1e-13
            )


def test_positive_intercept_and_raw_errors():
    for row in DATA["runs"]:
        a, b = settings(row["f"])
        # Absolute errors from the positive-cosine inverse and measured alpha.
        u, v = a["k"] + 5.1e-9, b["k"] - 5.1e-9
        assert 0 < u < v < 0.1
        bound = (15 + 3e-5) / (3 - 3.7e-6) * u / v * (pi + v) / (pi + u)
        assert row["controls"]["carrier_ratio"] < bound < 1.92
        assert (pi + b["k"] + 5.1e-9) / (pi + a["k"] - 5.1e-9) < 1.016
        assert v / u > 2.6
        for rec in row["controls"]["blank_examples"]:
            r = rec["radius"]
            q = sqrt(1 - r * r)
            y, z = [q + x * r * r / q for x in (15, 3)]
            high, low = p.gains([a, b], pi)
            intercept = rec["carrier_intercept"]
            inferred = (y - z) / (high - low)
            assert abs(intercept + inferred * low - z) < 1e-10
            assert abs(rec["ratio"] - y / z) < 1e-10
            if r == 0.25:
                assert intercept > 0 and y / z < 1.92
            else:
                assert intercept < 0 and (y - 0.1) / (z + 0.1) > 1.92


def test_independent_difference():
    for f in (-1, 0):
        a, b = settings(f)
        for offset in (0, 0.013, pi, -pi, 2 * pi):
            for scale in (0.07, -0.113):
                vals = []
                for d in (a, b):
                    x = d["k"] + offset
                    u, v = [
                        -0.88 + (0.3 * d["omega"] + sign * scale) / (x * d["v"])
                        for sign in (1, -1)
                    ]
                    vals.append(d["v"] * (u - v) / 2)
                got = p.origin(a["k"], b["k"], *vals)
                assert abs(got - offset) < 2e-10
        with pytest.raises(ValueError):
            p.origin(a["k"], b["k"], 0, 0)
