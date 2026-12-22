"""Independently check the clock branches, the raw signs, and the geometry margins."""

import json
from itertools import product
from math import acos, cos, pi, sqrt

from flint import ctx
import numpy as np
import pytest

from .. import trace
from ..echo.test_echo import compare
from . import runs, detour_runs, far_runs, travel


def independent_angles(pair, window):
    # Use ordinary radians, lifting the angles into [-4*pi,4*pi].
    lifts = []
    for lo, hi in pair:
        x, y = acos(hi), acos(lo)
        lifts.append(
            [
                (a + 2 * pi * k, b + 2 * pi * k)
                for a, b in ((x, y), (-y, -x))
                for k in (-1, 0, 1)
            ]
        )
    all_bounds = []
    for (x, y), (u, v) in product(*lifts):
        a, b = max(-window, 6 * (x - v) / pi), min(window, 6 * (y - u) / pi)
        if a <= b:
            all_bounds.append((a, b))
    result = []
    for a, b in sorted(all_bounds):
        if result and a <= result[-1][1] + 1.0e-10:
            result[-1][1] = max(result[-1][1], b)
        else:
            result.append([a, b])
    return result


def test_geometry_and_clocks():
    r = travel.report()
    compare(r, json.loads((runs.HERE / "travel.json").read_bytes()))
    assert r["short"]["writes"] == 4536 and r["long"]["writes"] == 3168
    for panel in (
        r["short"]["readings"]["1"],
        r["short"]["readings"]["11"],
        r["long"]["readings"],
    ):
        for row in panel.values():
            for t, pair in row["cosine"].items():
                for lo, hi in pair:
                    assert lo <= cos(int(t) * pi / 6) <= hi
                independent = independent_angles(pair, 2 if t == "9" else 6)
                np.testing.assert_allclose(
                    independent, row["separate"][t], atol=1e-10, rtol=0
                )
            assert len(row["allowed"]) == 1
            assert row["allowed"][0][0] <= 0 <= row["epsilon"] < 0.0081
            assert row["dmax"] < 0.156
            if "12" in row["separate"]:
                assert len(row["separate"]["10"]) == 3
                assert 0.188 < row["separate"]["12"][0][1] < 0.189
                for d, v in row["conditional"].items():
                    assert 6 - sqrt(36 - 4 * float(d) ** 2) == pytest.approx(
                        v["minimum_loss"]
                    )
                    assert v["lapse_needed"] > 1.022
    for row in r["long"]["loops"]:
        assert row["peak_after_return"] > 1.24
        assert row["M"] == [row["T"] - 1, row["T"] - 2]


def test_detects_loss_with_phase_offsets():
    # Sensitivity control, deliberately analytic, with different biases and
    # arbitrary unknown phases of the two instruments.
    def close(x):
        v = cos(x * pi / 6)
        return max(-1, v - 0.002), min(1, v + 0.002)

    with ctx.workprec(128):
        for loss in (0, 1, 0.18, 0.222, 5.8):
            z = travel.envelope(
                {t: [close(t + 0.39), close(t + 0.39 - loss)] for t in (10, 12)}, 6
            )
            assert any(a <= loss <= b for a, b in z["allowed"])
            assert any(a <= 0 <= b for a, b in z["allowed"]) == (loss == 0)
        with pytest.raises(ValueError, match="inconsistent"):
            travel.envelope({10: [close(10), close(9)], 12: [close(12), close(12)]}, 6)


@pytest.mark.parametrize("source", [runs, detour_runs, far_runs])
def test_operators_and_signs(source):
    # Independent five-component ordered propagator. It uses no detector draws.
    # Compare each bisection sign only after predicting the full instrument.
    rows = json.loads(source.BOOK.read_bytes())["cases"]
    settings = {}
    for c, (key, arm) in zip(source.cases(), source.load(), strict=True):
        if source == detour_runs:
            name, route, q, home, j, k = c
            T = 9
        elif source == far_runs:
            name, T, route, q, j, k = c
            home = 11
        else:
            name, T, q, j, k = c
            home, route = 11, 0
        assert name == key
        i, t, h = arm
        if k == 1:
            probs = trace.probabilities((i, t, np.zeros_like(h)), j=j, origin=home)[-1]
        ref = settings.setdefault((T, route, q), (i, t, h))
        assert i == ref[0]
        for z in t:
            np.testing.assert_array_equal(t[z], ref[1][z])
        np.testing.assert_array_equal(h[:-1], ref[2][:-1])
        active = [5, 15] if source == detour_runs else [5]
        if len(active) == 1:
            assert h[-1, 15] == ref[2][-1, 15]
        np.testing.assert_array_equal(
            probs[active] > rows[name]["uniform"], h[-1, active] > 0
        )
    assert len(rows) == {runs: 432, detour_runs: 504, far_runs: 288}[source]
