"""First possible appointment, explicit two-turn blocks and deposited forecasts."""

import json
from math import cos, sin, sqrt, pi

import numpy as np

from . import third_crossing as t


def block(d, g):
    w = sqrt(g * g + d * d / 4)
    return np.exp(-1j * (g + d / 2)) * (
        cos(w) * np.eye(2) + 1j * sin(w) / w * np.array([[d / 2, g], [g, -d / 2]])
    )


def test_first_possible_filtered_reply():
    # Independent factorization into two 2x2 blocks and two outer transfers.
    for arm in json.loads(t.eg.INPUT.read_bytes())["arms"]:
        for f in (-3, -2, -1, 0):
            g = pi / 4
            a, b = (2 * f + 3) / 36, 1 / 12
            for extra, fee in ((0.0, 0.0), (-f / 18, 0.0), (0.027, -0.002)):
                u, v = block(a, g)[:, 0]
                s, h = block(b, g)[:, 0] * np.exp(-1j * fee)
                w = v * np.exp(-1j * a)
                seat2 = (block(a, g) @ [u, w * s * s])[1]
                x, y = w * h * h * block(a + 1 / 6 + extra, g)[:, 0]
                row = t.replay(arm, f, extra, fee)
                np.testing.assert_allclose(
                    row["seat"],
                    [
                        abs(v) ** 2,
                        abs(v * s) ** 2,
                        abs(seat2) ** 2 + abs(w * s * h) ** 2 + abs(y) ** 2,
                    ],
                    atol=2e-14,
                    rtol=0,
                )
                np.testing.assert_allclose(
                    [row["flag"], row["double"], row["odd_flag"]],
                    [abs(w * h * h) ** 2, abs(y) ** 2, abs(x - y) ** 2 / 2],
                    atol=2e-14,
                    rtol=0,
                )
                assert t.signed(row).contains((a + 1 / 6 + extra) / (2 * g))


def test_offset_and_unknown_exposure():
    # A common linear central cost cancels. No short-angle branch is needed here.
    def read(d, g, amplitude):
        x, y = block(d, g)[:, 0] * amplitude
        return ((abs(x) ** 2 + abs(y) ** 2) / 2 - abs(x - y) ** 2 / 2) / abs(y) ** 2

    for bias in (-0.04, 0.03):
        for g in (0.7, 1.8):
            low = read(bias - 0.08, g, 1)
            high = read(bias + 0.08, g, 1)
            a = bias - 0.015
            span = (read(a + 0.16, g, 0.2 + 0.15j) - read(a, g, 1)) / (high - low)
            assert abs(span - 1) < 1e-12


def test_held_records_and_imitation():
    data = json.loads(t.OUT.read_bytes())

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        elif isinstance(a, float):
            assert abs(a - b) < 1e-9
        else:
            assert a == b

    check(t.report(), data)
    for arm in data["paths"]:
        assert arm["chi_over_g"][0] < 1 / (27 * pi) < arm["chi_over_g"][1]
        for row in arm["rows"]:
            f = row["f"]
            native, changed = row["native"], row["screened"]
            assert native["passes"] and changed["passes"] == (f == 0)
            lo, hi = native["relative"]
            assert 0.9992 < lo < 1 < hi < 1.0008
            assert changed["relative"][0] < 1 - f / 3 < changed["relative"][1]
            for trial in (native, changed):
                assert (
                    abs(trial["measured"] - trial["replay"]["seat"][2])
                    < data["third_tolerance"]
                )
            if f:
                assert row["prediction"][0] - changed["measured"] > 2e-5
                assert changed["relative"][0] > 1.33
            assert abs(row["fee"]) < 0.00062
            assert abs(row["imitated"] - changed["replay"]["seat"][2]) < 1e-14
            np.testing.assert_allclose(
                row["fee_relative"], native["relative"], atol=1e-10, rtol=0
            )
