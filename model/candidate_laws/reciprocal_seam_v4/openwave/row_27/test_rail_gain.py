"""Stopped shots, transfer calibration and the restricted filter class."""

import json
from math import exp, hypot, pi, sin, sqrt

import numpy as np
import pytest

from . import rail_gain as m


def test_replay():
    old = json.loads(m.OUT.read_text())
    new = m.report(old["extract"])
    assert 160 * exp(-2 * old["extract"]["shots"] * m.EPS**2) < 0.00041
    for key, panel in new["panels"].items():
        recorded = old["panels"][key]
        assert recorded["ranks"] == panel["ranks"] == [6, 5, 11]
        assert (
            panel["increment"]["held_bounds"][1] < panel["write_two"]["held_bounds"][0]
        )
        for name in m.FILTERS:
            current, stored = panel[name], recorded[name]
            assert current["held"] == stored["held"] < 1
            assert current["held_bounds"] == stored["held_bounds"]
            for stop, saved in zip(current["stops"], stored["stops"], strict=True):
                for field, value in stop.items():
                    assert value == pytest.approx(saved[field], abs=1e-12, rel=0)
    # G to B is two charged exchanges, electric price difference 1/108.
    w = hypot(pi / 4, 1 / 216)
    early = old["extract"]["panels"]["Q"]["squares_fourths"][0]
    assert early[3] == 19**2 * early[0] and early[0] % 19**2 == 0
    exact = (4 * w / (pi * sin(w))) ** 4
    assert abs(exact - 4.000059654022066) < 1e-12
    observed = new["panels"]["Q"]["write_two"]["stops"][0]
    assert observed["bounds"][0] < exact < observed["bounds"][1]
    assert observed["forecast"] == pytest.approx(exact, abs=1e-12, rel=0)


def test_sharp_support_and_no_fixed_quartic():
    rail = json.loads(m.rm.OUT.read_text())
    both = [[1] * 11]
    for name, panel in rail["panels"].items():
        # The first five noncentral projective rays remain distinct anywhere
        # in the reported half-bin intervals, even before lattice recovery.
        xy = [row[1:] for row in panel["held"]]
        for i in range(1, 6):
            x, y = xy[i]
            for X, Y in xy[1:i]:
                assert 2 * abs(x * Y - X * y) > abs(x) + abs(y) + abs(X) + abs(Y) + 1
        grid = np.rint(np.array(xy) * [162, 1458] / rail["denominator"]).astype(int)
        assert m.ranks(grid.tolist()) == [6, 5, 11]
        u, v = grid.T
        both.extend([c.tolist() for c in (u, v, u * u, u * v, v * v)])
        # Absolute square fails even for an affine electric input and a
        # separately chosen quadratic per trigonometric column.
        x, y = grid[:7].T
        basis = np.stack([np.ones(7), x, y, x * x, x * y, y * y], axis=1)
        angle = 2 * pi * np.outer(np.arange(7), [1, 2, 3]) / 7
        trial = np.column_stack([np.cos(angle), np.sin(angle)])
        error = trial - basis @ np.linalg.lstsq(basis, trial, rcond=None)[0]
        assert np.isclose(np.linalg.norm(error) ** 2, 7 / 2, atol=1e-10, rtol=0)
        if name == "Q":
            assert x[:3].tolist() == [0, 0, 19]
    # Positive control on a common mixture. Column order P then Q.
    assert m.Matrix(both).det() == 47999264005993130156096


def test_independent_wick_normalization():
    rail = json.loads(m.rm.OUT.read_text())
    p = m.populations(json.loads(m.rm.FACES.read_text()), rail)
    x = np.rint(np.array(rail["panels"]["Q"]["held"])[:, 1] * 162 / 1e6)
    assert (
        abs(
            p[0][2]
            - ((pi / 4) * sin(hypot(pi / 4, 1 / 216)) / hypot(pi / 4, 1 / 216)) ** 4
        )
        < 1e-13
    )

    # Three-node quadrature is exact through degree five for a standard normal.
    def channels(scale, ga, gb):
        noise = np.array([-sqrt(3), 0, sqrt(3)])
        weights = np.array([1, 4, 1]) / 6
        z = scale * x[:, None] + noise
        a = ga * sqrt(2) * (z**2 - 1) @ weights
        b = gb * 4 * pi / sqrt(3) * (z**4 - 6 * z**2 + 3) @ weights
        return np.array([[q @ a, q @ b] for q in p])

    result = channels(0.05, 1, 1)
    np.testing.assert_allclose(result, channels(0.1, 0.25, 1 / 16), rtol=1e-12)
    a, b = result.T
    ratio = b / a**2
    np.testing.assert_allclose(
        ratio, [2 * pi / sqrt(3) * (q @ x**4) / (q @ x**2) ** 2 for q in p], rtol=1e-12
    )
    assert 0.6639 < ratio[1] / ratio[0] < 0.6755
