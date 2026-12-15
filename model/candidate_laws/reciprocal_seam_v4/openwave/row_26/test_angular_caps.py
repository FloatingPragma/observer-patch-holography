"""Two angle reports on a singlet, with and without a common detector orientation."""

import json
from math import comb, log, pi

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.spatial.transform import Rotation

from ...runner import check
from . import angular_caps as c
from . import local_ceiling


def test_exact_branching_on_all_columns():
    w = c.n.basis()[0]
    gram = w.T @ w
    for end in c.n.REGIONS:
        p18 = c.common.sectors(end)
        effects = local_ceiling.effects(end)
        for j in range(4):
            lhs = sum(v for (_, m, _), v in effects.items() if m == j)
            rhs = gram @ sum(int(40 * c.SPLIT[i, j]) * p for i, p in enumerate(p18))
            np.testing.assert_array_equal(120 * lhs, rhs)
    assert c.BASE * c.SPLIT == sp.Matrix([[4, 10, 9, 4]]) / 27
    tab = c.UNIT * c.SPLIT
    assert tab * c.A == sp.Matrix([sp.Rational(13, 90), sp.Rational(151, 540)])
    assert tab * c.W == sp.Matrix([sp.Rational(25, 768), sp.Rational(113, 2304)])
    x, y = sp.symbols("x y")
    assert tab * sp.Matrix([0, x, y, 2 * x]) == sp.Matrix([x, y])
    a, b, _ = c.coefficients()
    assert (a - 20 * (75 * y - 113 * x) / 93).expand() == 0
    assert (b - 38656 * x / 279 + 6656 * y / 93).expand() == 0


def test_rotated_instruments_and_aligned_bins():
    xyz = c.points()
    grid, h = c.panel()
    assert np.linalg.matrix_rank(h) == 4
    for d in range(1, 5):
        for right in [xyz, Rotation.from_rotvec([0.79, -0.24, 0.62]).apply(xyz)]:
            v = c.states(right, d)
            np.testing.assert_allclose(
                d * v.conj().T @ v / 12, np.eye(d), atol=1e-14, rtol=0
            )
            s = (1 - xyz @ right.T) / 2
            prob = c.joint(xyz, right, d)
            np.testing.assert_allclose(prob, d * s ** (d - 1) / 144, atol=2e-15, rtol=0)
            np.testing.assert_allclose(prob.sum(axis=0), 1 / 12, atol=2e-15, rtol=0)
            assert abs((prob * s).sum() - d / (d + 1)) < 1e-14
        wanted = d * grid ** (d - 1) * np.array([1, 5, 5, 1]) / 12
        np.testing.assert_allclose(h[d - 1], wanted, atol=2e-15, rtol=0)
        vol = quad(
            lambda t: d
            * np.sin(t) ** (2 * d - 2)
            * np.sin(2 * t)
            * (t - np.sin(2 * t) / 2)
            / (2 * pi),
            0,
            pi / 2,
        )[0]
        assert abs(vol - float(c.W[d - 1])) < 2e-15
        np.testing.assert_allclose(
            c.invert(wanted), [d / (d + 1), vol, log(d)], atol=1e-14, rtol=0
        )


def test_calibrated_means_and_distinct_controls():
    data = c.report()
    check(data, json.loads(c.OUT.read_bytes()))
    assert max(data["probability_error_factors"]) < 6.365
    a, b, k = data["alpha_beta_constant"]
    assert 0.875 < a < 0.876 and b > 17
    assert data["blank"]["w"] - data["volume_at_mean_area"] > 0.018
    assert data["aligned_only_fit"][0] > 1.95
    for end, rows in data["mixture"].items():
        for r in rows:
            assert abs(r["unresolved"] - a * r["a"] - b * r["w"] - k) < 1e-13
        np.testing.assert_allclose(
            np.mean([r["angular_rates"] for r in rows], axis=0),
            data["blank"]["angular_rates"],
            rtol=0,
            atol=2e-14,
        )
        i = 2 * c.n.REGIONS.index(end)
        for j in range(4):
            expected = log(2 + j - i) / 6000 if i <= j < i + 2 else 0
            assert (
                abs(rows[j]["unresolved"] - data["blank"]["unresolved"] - expected)
                < 1e-13
            )
    q = data["equal_volume"]
    assert q["dw"] == "0" and sp.Rational(q["da"]) == -sp.Rational(93, 20 * 188 * 6000)
    assert abs(a * float(sp.Rational(q["da"])) - q["dZ"]) < 2e-16
    # Reverse the sign of the reported separation, including the volume.
    other = sp.Matrix(
        [sp.Rational(comb(2 * d, d), 4 * (d + 1) * 4**d) for d in range(1, 5)]
    )
    eq = c.UNIT * c.SPLIT * sp.Matrix.hstack(-c.A, other)
    assert float((eq.inv() * sp.Matrix([log(2), log(3)]))[0]) < 0
