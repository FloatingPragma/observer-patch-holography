"""Check the guide, the signed control and the reduced design separately."""

from itertools import product
import json
from math import cos, hypot, pi, sin

import numpy as np

from ...runner import check
from . import guide_price as a


def rates(g, d):
    w = hypot(g, d / 2)
    p = (g * sin(w) / w) ** 2
    return np.array([cos(2 * w) + 2 * p, p, (1 - p * d / g) / 2])


def test_signed_contact_and_error():
    data = json.loads(a.OUT.read_bytes())
    check(a.report(), data)
    x, _, y = data["runs"]
    assert x["odd"] < 0.5 < y["odd"]
    assert abs(x["odd"] + y["odd"] - 1) < 1e-12
    for row in data["runs"]:
        p, u = row["transfer"], row["odd"]
        d = (6 * row["f"] + 9) / 108
        np.testing.assert_allclose(
            rates(pi / 4, d), [row["c_read"], p, u], rtol=0, atol=1e-12
        )
        assert abs(row["chi"] - data["star_chi"]) < 1e-12
        assert abs(row["g"] - data["neutral_g"]) < 1e-12
        for e, h in product((-1e-9, 1e-9), repeat=2):
            c, g, delta = a.decode(p + e, u + h)
            assert abs(g - pi / 4) < 2e-9 and abs(c - row["c_read"]) < 3e-10
            assert abs(delta - d) < 4e-9


def test_derivative_and_control():
    for row in json.loads(a.OUT.read_bytes())["runs"]:
        g, d = row["g"], row["detuning"]
        c, p, u = rates(g, d)
        x = 1 - np.cos(a.PITCHES)
        j = np.array(a.PITCHES) * np.sin(a.PITCHES)
        b = row["slopes"]["dp_dc"]
        step = 1e-5

        def tangent(a, h):
            return (
                rates(g + step * a, d + step * h) - rates(g - step * a, d - step * h)
            ) / (2 * step)

        dc, dp, _ = tangent(0, 1)
        assert abs(dp - b * dc) < 1e-9
        assert 0.1073 < b < 0.1074
        design = a.design(c, p)
        reduced = np.column_stack((design[:, :2], (1 - b * x) / j))
        assert np.linalg.norm(np.linalg.inv(reduced[:3]), np.inf) < 4.14
        fixed = row["slopes"]["predict"]
        np.testing.assert_allclose(fixed @ reduced[:3], reduced[3], rtol=0, atol=1e-9)
        # The two independently varying contact parameters span both nuisances.
        jac = np.column_stack((tangent(1, 0), tangent(0, 1)))
        assert abs(np.linalg.det(jac[:2])) > 0.02
        assert abs(row["slopes"]["missed"]) > 0.53
        crit = 1 - cos(row["k_star"])
        for dg, dd in [(0, 1), (1, 0), (0.21, -0.11)]:
            dc, dp, du = tangent(dg, dd)
            assert abs(crit * dp - dc + 2 * (1 - 2 * u) * du / p) < 1e-9
            true = (x * dp - dc) / (p * j)
            odd = -2 * (1 - 2 * u) * du / (p * p * j)
            mat = np.column_stack((design[:, :2], (x - crit) / j))
            assert np.linalg.norm(np.linalg.inv(mat[:3]), np.inf) < 44
            got = np.linalg.solve(mat[:3], (true - odd)[:3])
            np.testing.assert_allclose(got, [0, 0, dp / p], atol=1e-7, rtol=0)
