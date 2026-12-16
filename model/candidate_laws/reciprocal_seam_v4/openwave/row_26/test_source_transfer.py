"""Test the reconstruction and its resolution on independent scalar profiles."""

from itertools import combinations
import json

import numpy as np
import pytest
import sympy as sp

from . import source_transfer as s

r = s.r


def test_rank_and_minimum_on_the_six_spokes():
    def row(i):
        x = list(map(int, r.POINTS[i]))
        return sp.Matrix([x + r.row(x) + [0]])

    # Unknowns are the three linear, six quadratic and one common offset.
    def means(i):
        a = row(i)
        return sp.Matrix([[v / (2 if k < 3 else 3) for k, v in enumerate(a)][:9] + [1]])

    tips = sp.Matrix.vstack(*(row(i) for i in r.STATIONS))
    panel = tips.col_join(sp.Matrix.vstack(*(means(i) for i in s.SHOTS)))
    assert panel.nullspace() == [sp.Matrix([0, 0, 0, 0, -1, 0, 0, 1, 0, 0])]
    # With just two, some null mode always changes the Laplacian.
    trace = sp.Matrix(
        [
            [0, 0, 0, 1, 0, 0, 1, 0, 1, 0],
            [0, 0, 0, 0, 1, 1, 0, 1, 0, 0],
        ]
    )
    for i, j in combinations(r.STATIONS, 2):
        m = sp.Matrix.vstack(tips, means(i), means(j))
        assert m.col_join(trace).rank() > m.rank()


def test_every_jet_and_common_drift():
    for jet in np.eye(10):

        def profile(k, t):
            x = t * r.POINTS[k]
            a, b, c = x
            return jet[:3] @ x + jet[3:9] @ [a * a, a * b, a * c, b * b, b * c, c * c]

        n = {i: profile(i, 1) for i in r.STATIONS}
        means = {i: (4 * profile(i, 0.5) + n[i]) / 6 + jet[9] for i in r.STATIONS}
        out = s.read(n, {i: means[i] for i in s.SHOTS})
        np.testing.assert_allclose(out["gradient"], jet[:3], atol=1e-12)
        assert out["drift"] == pytest.approx(jet[9], abs=1e-12)
        assert out["held"] == pytest.approx(means["Y"], abs=1e-12)
        a, b, c, d, e, f = jet[3:9]
        hess = [[2 * a, b, c], [b, 2 * d, e], [c, e, 2 * f]]
        assert out["lap"] == pytest.approx(
            np.trace(np.linalg.solve(r.G, hess)), abs=1e-12
        )
        for i in r.STATIONS:
            slope = -(profile(i, -1) + 3 * n[i]) / 2
            assert out["radial_release"][i] == pytest.approx(
                slope / np.sqrt(r.square("2" + i)), abs=1e-12
            )


def test_flights_and_receipt():
    old = json.loads(s.OUT.read_bytes())
    result = s.report()
    for k in ("manifest", "markers"):
        assert result[k] == old[k]
    for k in ("echo_control", "gains_lap_and_held"):
        for key, values in result[k].items():
            np.testing.assert_allclose(values, old[k][key], rtol=1e-12)
    targets = result["conditional_targets"]
    saved = old["conditional_targets"]
    assert targets["counts_sha256"] == saved["counts_sha256"]
    for key in ("F", "R"):
        np.testing.assert_allclose(
            targets["from_simulated_counts"][key],
            saved["from_simulated_counts"][key],
            rtol=1e-12,
        )
    assert 0.76 < targets["ratio_R_over_F"][0] < 1 < targets["ratio_R_over_F"][1] < 1.38
    laps = {k: v["lap"] for k, v in r.cases().items()}
    laps["zero_pressure_trace"] = 3.0
    for k, expected in laps.items():
        for key, drift in (("free", -0.07), ("watch", -0.03)):
            current = result["synthetic"][k][key]
            assert current["lap"] == pytest.approx(expected, abs=2e-6)
            assert abs(current["held_error"]) < 1e-8
            assert abs(current["drift"] - drift) < 1e-8
            assert current["lap"] == pytest.approx(
                old["synthetic"][k][key]["lap"], abs=2e-6
            )
    assert abs(result["synthetic"]["zero_pressure_trace"]["geometric_residual"]) < 1e-5


def test_direction_dependent_drift_can_imitate_a_hidden_conformal_change():
    n = dict.fromkeys(r.STATIONS, 0.0)
    drift = {k: -1 / 6 if sum(r.POINTS[k]) else 0 for k in s.SHOTS}
    out = s.read(n, drift)
    assert out["lap"] == pytest.approx(30 + 12 * r.S)
    assert out["held"] == pytest.approx(-1 / 6)


def test_every_straight_crossing_and_native_ping_sites():
    # The missed mode has this same chord mean for a crossing of either sign.
    pin, positions, _ = s.tip.chart()
    receipt = json.loads(s.OUT.read_text())
    assert receipt["manifest"] == pin
    layers = {name: int(sum(x)) for name, x in positions.items()}
    assert list(layers.values()).count(-1) == list(layers.values()).count(0) == 17
    cross = 0
    for a, b in combinations(layers.values(), 2):
        at_mid = sp.Rational(a + b, 2)
        mean = 4 * at_mid * (at_mid + 1) / 6
        assert mean == -sp.Rational((a - b) ** 2, 6)
        cross += a != b
    assert cross == 289
    assert receipt["first_hops"] == {"1": [9, 12], "3": [8, 11]}
    for i in "13":
        # Nearest return observed after one contact each way, with no
        # intermediate holder and no other layer between launch and arrival.
        assert layers[receipt["markers"]["2"]] != layers[receipt["markers"][i]]


def test_same_flight_cancels_arbitrary_launch_drift_except_midpoint_blindness():
    x, lin, q = sp.symbols("x l q")
    n = lin + q
    residual = lin * (1 - x) / 2 + q * (1 - x**2) / 3 - (1 - x) * n / 2
    assert sp.expand(residual - (1 - x) * (2 * x - 1) * q / 6) == 0
    controls = json.loads(s.OUT.read_text())["synthetic"]
    assert controls["hidden"]["quarter"]["1"] == pytest.approx(-1 / 16, abs=1e-8)
    for name, case in r.cases().items():
        linear = np.array(s.tip.CALIBRATIONS[name][0])
        clocks = r.read_clocks(case["echo"])
        for f in (0.25, 0.5, 0.75):
            result = s.split(linear, case, clocks, f)
            if f == 0.5:
                assert max(map(abs, result.values())) < 1e-8
            else:
                assert result["lap"] == pytest.approx(case["lap"], abs=3e-6)
