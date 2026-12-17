"""A detector at either stop, with no transmitted phase standard."""

import json
from functools import cache
from math import atan, cos, hypot, sin

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

from . import polarization as p

report = cache(p.report)


def near(actual, saved):
    if isinstance(saved, dict):
        assert saved.keys() == actual.keys()
        for k in actual:
            near(actual[k], saved[k])
    elif isinstance(saved, list):
        for a, b in zip(actual, saved, strict=True):
            near(a, b)
    elif isinstance(saved, float):
        assert actual == pytest.approx(saved, rel=0, abs=2e-12)
    else:
        assert actual == saved


def test_local_electric_prediction_and_controls():
    data = report()
    near(data, json.loads(p.FILE.read_bytes()))
    assert data["homes"] == [1513561408, 1513561920]
    assert [b - a for a, b in zip(*data["times"], strict=True)] == [-1] * 4 + [1] * 3
    g, d = data["guide"]
    for row in data["blocks"]:
        m = row["n"]
        first, second = row["first"], row["second"]
        x, y = first
        assert first == pytest.approx(p.predicted(g, d, m), abs=1e-12, rel=0)
        assert second == pytest.approx(p.predicted(g, d, 2 * m), abs=1e-12, rel=0)
        assert row["field_reversed"] == pytest.approx([x, 1 - y], abs=1e-12, rel=0)
        assert p.rate(True, m, copy=0) == pytest.approx(0.5, abs=1e-12, rel=0)
        assert row["copied_midway"] == pytest.approx(
            [2 * x * (1 - x), 0.5 + (y - 0.5) * (1 - 2 * x)], abs=1e-12, rel=0
        )
    for n, hit in zip((1, 2, 103, 257), data["sharp_bank"][:4], strict=True):
        assert abs(p.rate(False, n) - hit) < p.pair_window.EPS
    assert abs(data["interrupted257"][0] - data["sharp_bank"][4]) < p.pair_window.EPS
    for win in data["windows"]:
        assert (
            max(
                abs(a - b)
                for a, b in zip(
                    (win["sharp"], win["excess"]), win["limit"], strict=True
                )
            )
            < win["z"] ** p.LAST + 1e-12
        )
        assert abs(win["ratio"] - 2 * d / (9 * g)) < 1e-12
    assert data["windows"][-1]["excess"] > 2.85 * data["windows"][0]["excess"]


def test_independent_clocks_and_copy_rejection():
    data = report()
    with ctx.workprec(128):

        def band(x):
            return arb(x, "1e-5")

        for row, i in zip(data["blocks"], (0, 2, 3), strict=True):
            # Substitute the LDC sharp counts rather than simulated central rates.
            bank = data["sharp_bank"]
            first = [band(bank[i]), band(row["first"][1])]
            second = [band(x) for x in row["second"]]
            if i == 0:
                second[0] = band(bank[1])
            k, ny2, defect = p.axis(first, second)
            assert abs(k - arb(".011789255")) < arb(".000018")
            assert ny2 < arb(".000038") ** 2
            assert defect.contains(0)
            _, _, bad = p.axis(first, [band(x) for x in row["copied_midway"]])
            assert bad < arb("-.11")


def test_complex_action_matching_all_sharp_results_and_first_strict():
    g, d = report()["guide"]
    w = hypot(g, d)
    angle = 2 * atan(sin(2 * w) / ((d / w) * (1 - cos(2 * w))))
    h = np.array([[-d, -g * np.exp(-1j * angle)], [-g * np.exp(1j * angle), d]])

    def rates(n):
        u = expm(-1j * n * h)
        return [abs(u[1, 0]) ** 2, abs(u[1, 0] - u[1, 1]) ** 2 / 2]

    assert rates(1) == pytest.approx(p.read(1), abs=1e-13, rel=0)
    assert abs(rates(257)[0] - p.rate(False, 257)) < 1e-12
    assert p.rate(True, 2) - rates(2)[1] > 0.1057
    k, ny2, defect = p.axis(rates(1), rates(2))
    assert k == pytest.approx(2 * d / (9 * g * cos(angle)), abs=1e-14)
    assert ny2 == pytest.approx((g * sin(angle) / w) ** 2, abs=1e-14)
    assert abs(defect) < 1e-14


def test_window_strength_from_sharp_gap_and_independent_guide():
    data = report()
    with ctx.workprec(128):
        x, y = [arb(v, "1.75e-7") for v in data["sharp_bank"][:2]]
        mu2 = 4 - y / x
        assert abs(mu2 - arb("2.004418")) < arb(".0000014")
        g, d = data["guide"]
        r = arb(d, ".0000162") / arb(g, ".0000021")
        for win in data["windows"]:
            z = arb(win["z"])
            q2 = (1 - z) ** 2 / z
            prediction = r * (1 + z) * x / (q2 + mu2)
            assert abs(prediction - win["excess"]) + z**p.LAST < arb(".000009")
