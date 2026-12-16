"""Independent bank, overlap, spatial and smooth-ball checks."""

from fractions import Fraction
from itertools import combinations
import json
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad

from . import screen_area as area
from . import screen_inputs as source


def test_two_homes_and_finite_clearance():
    data = source.read()
    saved = json.loads(area.OUT.read_text())
    replay = area.receipt()
    for key in set(replay) - {"tetrahedra"}:
        assert saved[key] == replay[key]
    # Direct floating bank embedding in the second home's normalized axes.
    routes = np.asarray(data["routes"])
    a, b, c = basis = np.array(data["bank"])
    axes = np.array([a + b - 2 * c, a - b, a + b + c])
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    index = np.searchsorted(routes[:, 0], data["pairs"])
    h = routes[index, 1:] @ basis @ axes.T / np.linalg.norm(a - b)
    np.testing.assert_allclose(h[:, 0, ::2], h[:, 1, ::2], atol=2e-12, rtol=0)
    mid = h.mean(axis=1)
    mid[:, 2] = abs(h[:, 0, 1] - h[:, 1, 1]) / 2
    base = mid[0].copy()
    anchors = mid[[data["ids"].index(i) for i in data["refs"]]]
    anchors = np.vstack([anchors, anchors[-1] * [1, 1, -1]]) - base
    pts, ends = area.lattice(data)
    np.testing.assert_allclose(pts * np.sqrt(area.AXES) / 2, mid - base, atol=2e-12)
    np.testing.assert_allclose(ends * np.sqrt(area.AXES) / 2, anchors, atol=2e-12)
    p = [18 * sqrt(3) / 37, 19 / 37, 6 / 37]
    direction = mid[:, None] - base - anchors
    dist2 = np.square(direction).sum(axis=2)
    assert dist2.max() < 42**2
    foot = np.sum((p - anchors) * direction, axis=2) / np.maximum(1e-15, dist2)
    r = p - anchors - foot.clip(0, 1)[:, :, None] * direction
    assert abs(np.square(r).sum(axis=2).min() - 63 / 120472) < 1e-13
    assert Fraction(*saved["minimum_square"]) == Fraction(63, 120472)
    assert np.isclose(p @ np.asarray(p), 1)
    # A path touching the support must pay the detour, even at maximal shrinkage.
    assert (1 - Fraction(3, 10**7)) * (42**2 + 4 * Fraction(12, 1000) ** 2) > 42**2


def test_areas_and_shear_from_vertices():
    saved = json.loads(area.OUT.read_text())["tetrahedra"]
    measured = []
    for row in saved:
        t = row["shear"]
        p = np.array([[0, 0, 0], [-sqrt(3), -t * sqrt(3), 0], [0, -1, 0], [0, 0, 1]])

        def totals(vertices):
            def area2(x, y, z):
                m = np.stack([y - x, z - x])
                if m.shape == (2, 2):
                    return np.linalg.det(m) ** 2 / 4
                return np.linalg.det(m @ m.T) / 4

            return sum(sqrt(max(0, area2(*tri))) for tri in combinations(vertices, 3))

        assert abs(totals(p) - row["area"]) < 1e-12
        assert abs(row["volume"] - sqrt(3) / 6) < 1e-12
        assert abs(row["xy_square"] - np.sum((p[1] - p[2]) ** 2)) < 1e-12
        planes = [totals(p[:, :2] + p[:, 2:] * [0, j]) for j in (-1, 1)]
        np.testing.assert_allclose(planes, row["plane_totals"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(planes, [sqrt(3), 2 * sqrt(3)], atol=1e-12, rtol=0)
        measured.append(totals(p))
    assert measured[1] > measured[0] > measured[2]


def test_ball_integrals():
    # z=(r-1)/δ. f(r)r² is the derivative of (r-1) times a smooth cutoff.
    def bump(z):
        return exp(-(z**2) / (1 - z**2)) if abs(z) < 1 else 0.0

    def weighted(z):
        return bump(z) * (1 - 2 * z**2 / (1 - z**2) ** 2)

    assert abs(quad(weighted, -1, 0, epsabs=1e-12)[0]) < 1e-12
    assert weighted(0) == 1
    area_slope = 2 * np.pi * quad(lambda z: z * bump(z), 0, 1)[0] / 200**2
    assert 3.16e-5 < area_slope < 3.18e-5
