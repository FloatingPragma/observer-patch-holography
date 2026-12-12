"""Synthetic exterior checks using independent spatial and light intervals."""

import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad


def test_static_averaging():
    # h and phi are independent metric changes. Allow a constant change
    # in the radial light clock scale on both comparisons.
    a, b = 2.0, 5.0

    def h(x):
        return 0.2 / x + 0.003 * x

    def phi(x):
        return -0.11 / x + 0.02 / x**2 + 0.003 * x * x

    def delay(x, scale):
        return h(x) - phi(x) + scale

    def U(x, scale):
        return x * (scale - phi(x))

    # Common 8 pi divided out here.
    actual = quad(
        lambda x: 2 * x * (0.11 - 0.04 / x + 0.006 * x**3) / (b * b - a * a), a, b
    )[0]
    Fdiff = quad(lambda x: x * x * h(x), a, b)[0]
    Q = 2 * Fdiff / (b * b - a * a)
    for scale in (0, -0.06, 0.19):
        optical = (
            quad(lambda r: r * r * delay(r, scale) + 2 * r * U(r, scale), a, b)[0]
            - (b * b * U(b, scale) - a * a * U(a, scale))
        ) / (b * b - a * a)
        np.testing.assert_allclose(2 * optical - Q, actual, atol=2e-14, rtol=0)


def test_completion_signs():
    for rate, expected in [(0, (-1, 1)), (1.5, (0, 0)), (2, (1, -1))]:
        r = 20.0
        M = 3 - rate
        radial = 2 * (rate - M) / r**3
        side = (M - rate) / r**3
        np.testing.assert_allclose(radial + 2 * side, 0, atol=1e-14)
        assert (np.sign(radial), np.sign(side)) == expected
        assert (M + rate) / 2 == 1.5
        assert (M + rate - 2 * M) / r**3 == radial / 2


def test_sharp_profile():
    R = 1.96
    for gamma in (2, 3, 4, 5):
        beta = 1 - 1 / gamma**2
        J = (R ** (2 + 2 * beta) - 1) / ((1 + beta) * (R * R - 1)) - 1
        for D in (0.15, -0.25):
            optical = 0.6
            L = optical + D

            def M(r):
                return optical + D * r ** (2 * beta)

            Q = quad(lambda r: 2 * r * M(r) / (R * R - 1), 1, R)[0]
            np.testing.assert_allclose(
                L - 2 * (Q - L) / J, 2 * optical - M(1), atol=1e-14
            )


def test_original_and_three_cut_records():
    path = Path(__file__).parent
    data = json.loads((path / "readings.json").read_text())
    old = json.loads((path.parent / "stress/pooled/readings.json").read_text())
    for period, g in data.items():
        assert len(g) == 6
        for j in range(3):
            trial = g["0,1"][j]
            assert trial["central_difference"] < 0
            assert any(v[j]["signs"] == [-1, 1] for v in g.values())
            for v in g.values():
                assert v[j]["3"][0] >= 0.125131
            mat = np.array(trial["three_preparations"])
            np.testing.assert_allclose(
                np.linalg.det(mat), trial["determinant"], atol=1e-13
            )
            assert (
                old[period]["0,1"][j]["inner"][0]
                <= mat[0, 0]
                <= old[period]["0,1"][j]["inner"][1]
            )
            for k, name in enumerate(("left", "right")):
                areas = np.array([241, 517, 931])
                val = np.diff(areas * mat[0]) / np.diff(areas)
                np.testing.assert_allclose(val[k], trial["central_" + name], atol=1e-9)
