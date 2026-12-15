"""Native channel, independent inversion controls and synthetic optical alternatives."""

from hashlib import sha256
import json
from math import sqrt

import numpy as np
import sympy as sp

from . import pair_shape as p

DATA = json.loads(p.OUT.read_bytes())


def test_recorded_setting_and_forecasts():
    got = p.report()
    assert (
        got["source_sha256"]
        == DATA["source_sha256"]
        == sha256(p.clock.OUT.read_bytes()).hexdigest()
    )
    assert got["chart"] == DATA["chart"] and list(p.TILTS) == DATA["tilts"]
    source = json.loads(p.clock.OUT.read_bytes())
    for name, edges in DATA["arms"].items():
        slopes = (
            source["odd_slopes"][name]["initial"] if name != "reference" else [0] * 5
        )
        for edge, r in enumerate(edges):
            for key in r:
                np.testing.assert_allclose(
                    got["arms"][name][edge][key], r[key], atol=1, rtol=0
                )
            t = p.infer(r["match"])
            np.testing.assert_allclose(
                t, [1, 0.25, 0.25, 0.5, 0.5, 0.25, 0.25, -0.125], atol=3e-9, rtol=0
            )
            # Direct check of held effects and marker contribution.
            m = np.array(r["match"]) / DATA["unit"]
            assert abs(m[0, 0, 0] - (3 / 8 - slopes[edge] / 1024)) < 6e-13
            np.testing.assert_allclose(
                m[2, 2], m[0, 0, 0] + np.array([0, -1 / 16]), atol=1e-12, rtol=0
            )
            x, y = np.array(r["hit"]) / DATA["unit"]
            assert abs(x[0] - x[1] - t[-1]) < 1e-10
            assert abs(y[0] - y[1] + t[-1]) < 1e-10


def test_full_guide_including_the_other_active_contacts():
    # All 729 columns. Partial trace before either reset by fixing the old
    # values on the two sites. Other visits on the matching remain live.
    wall = p.clock.wall
    for j in range(5):
        order = wall.A if j % 2 else wall.B
        e = np.moveaxis(p.clock.six.GRID, (j, j + 1), (0, 1)).reshape(9, -1)
        # Pull back through the isolated native visit by checking its
        # equivalent tensor factorization on the entire six-holder space.
        z = wall.turn(np.eye(729), order)[e]
        v = wall.turn(np.eye(729), [k for k in order if k != j])[e]
        np.testing.assert_allclose(
            z.reshape(9, -1), p.U @ v.reshape(9, -1), atol=1e-14, rtol=0
        )
    # Independent common-basis decoder, on arbitrary correlated inputs.
    np.testing.assert_allclose(p.MATCH, (np.eye(9) + p.SWAP) / 4, atol=1e-14, rtol=0)


def test_shape_inverse_and_moving_endpoints():
    # A common scale need not be one. Include unknown single-site terms.
    x = np.array([0, 0.12, 0.46])[:, None, None]
    y = np.array([0, 0.24, 0.63])[None, :, None]
    phase = np.array([1, -1])
    d = x + y - 2 * x * y - 2 * phase * np.sqrt(x * y * (1 - x) * (1 - y))
    for c in (0.93, 1, 1.07):
        u = 3 + 0.31 * x**2 + 0.7 * y * phase + c * d
        pred = p.infer((2 - u * p.ETA**2) * p.SCALE / 4)
        np.testing.assert_allclose(
            pred[:5], [c, 0.12, 0.24, 0.46, 0.63], atol=1e-12, rtol=0
        )
        assert abs(pred[5] - c * 0.46 * 0.63) < 1e-12


def test_inverse_error_bound():
    # Absolute error 10^-8 per probability. Enclose each mixed contrast.
    e = 32e-8
    hmin = (1 / 8 - e) / (1 / 16 + e)
    hmax = (1 / 8 + e) / (1 / 16 - e)
    kmin = ((sqrt(3) / 8 - e) / (3 / 16 + e)) ** 2 / hmax
    kmax = ((sqrt(3) / 8 + e) / (3 / 16 - e)) ** 2 / hmin
    xmin = (1 - kmax) / (hmax - kmax)
    xmax = (1 - kmin) / (hmin - kmin)
    assert 1 - 0.0001 < (1 / 16 - e) / xmax**2 < (1 / 16 + e) / xmin**2 < 1 + 0.0001


def test_optical_twin_and_local_inverse():
    # Exact sign change brackets a positive nonconstant folded solution.
    h = 2 * sp.sqrt(2) - 2

    def shoot(a):
        b = sp.expand((1 + h) * a - h * a**3)
        c = sp.expand((2 + h) * b - a - h * b**3)
        assert 0.66 < b < 0.68 and 1.24 < c < 1.26
        return sp.expand((1 + h) * c - b - h * c**3)

    assert shoot(sp.Rational(39285, 100000)) * shoot(sp.Rational(39286, 100000)) < 0
    row = DATA["synthetic"]
    g = 1 / sqrt(2)
    v = 2 * (1 - g)
    diff = np.diff(np.eye(6), axis=0)
    lap = diff.T @ diff
    n = np.array(row["lapse"])
    areas = []
    for half in (n, n[::-1]):
        lapse = np.r_[half, half[::-1]]
        gain = sqrt(row["gain_factor_squared"]) * lapse
        area = sqrt(g) * gain**2
        length = lapse / sqrt(g)
        np.testing.assert_allclose(
            (v * np.eye(6) + g * lap) @ gain, v * lapse**2 * gain, atol=1e-13, rtol=0
        )
        assert abs(area @ length - 6) < 1e-12
        np.testing.assert_allclose(
            area / length**2, g**1.5 * row["gain_factor_squared"], atol=1e-13, rtol=0
        )
        areas.append(area)
    assert abs(areas[1][0] / areas[0][0] - row["end_area_ratio"]) < 1e-12
    assert row["end_area_ratio"] > 10
    # First-order at a flat reference, using only variations of optical
    # area ratios. Construct actual displaced waves at fixed volume.
    m = np.eye(6) - g * lap / (2 * v)
    assert np.linalg.norm(np.linalg.inv(m), ord=2) < 4.829

    def control(t):
        gain = np.exp(t * np.array([1, 0, 2, -1, 0, 1]))
        lapse = np.sqrt(1 + g * (lap @ gain) / (v * gain))
        gain *= np.sqrt(6 / (lapse @ gain**2))
        return np.log(gain**2), np.log(gain**2 / lapse**2)

    eps = 1e-5
    a, o = (np.array(control(eps)) - np.array(control(-eps))) / (2 * eps)
    np.testing.assert_allclose(np.linalg.solve(m, o - o.mean()), a, atol=5e-8, rtol=0)


def test_finite_near_flat_bound():
    a = (1 + sqrt(2)) / 4
    e = np.expm1(0.01)
    d = 4 * a * e
    error = 4 * a * (e + d) / (1 - d)
    assert 0 < error < 0.085 and 1 / (2 * a - 1 - error) < 8.183
    lap = np.diff(np.eye(6), axis=0)
    lap = lap.T @ lap
    jac = np.eye(6) - a * lap
    assert abs(np.linalg.svd(jac, compute_uv=False)[-1] - (2 * a - 1)) < 1e-14
    # Check all 32 corners of the permitted edge-difference cube.
    for j in range(32):
        x = np.r_[0, np.cumsum([0.02 * (-1) ** ((j >> k) & 1) for k in range(5)])]
        w = np.exp(x / 2)
        u = 1 + 2 * a * (lap @ w) / w
        derivative = np.eye(6)
        for i in range(5):
            for lft, rgt in ((i, i + 1), (i + 1, i)):
                t = a * w[rgt] / (u[lft] * w[lft])
                derivative[lft, lft] -= t
                derivative[lft, rgt] += t
        assert np.linalg.norm(derivative - jac, ord=2) <= error + 1e-14
