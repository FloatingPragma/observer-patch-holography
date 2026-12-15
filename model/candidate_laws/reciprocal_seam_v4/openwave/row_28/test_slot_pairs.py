"""Distinct ways to average the six permutations on the same four launches."""

from itertools import permutations
import numpy as np

from . import ten_rays as t

SIGNS = np.array([1, -1])


def launches(m):
    # All four were used at the two opposite axial probes.
    pairs = []
    for sign in SIGNS:
        x = t.prepare(np.array([m, 0, 0, 0.1 * sign]))
        pairs.append([x[np.ix_(p, p)] for p in permutations(range(3))])
    return np.array(pairs)


def test_shared_or_independent_settings():
    key, _ = t.r.v.find(t.r.md.GROUP)
    x, y = launches(0.7), launches(0.3)
    same = np.outer(SIGNS, SIGNS)
    s0 = -0.14 - 0.02 * same
    s1 = -0.14 + 0.01 * same
    # The separate sign experiment. Keep the input choices fixed within
    # each reported pair. The scalar is computed from the two readings.
    s = np.array(
        [[[[t.separation(a, b) for b in yy] for a in xx] for yy in y] for xx in x]
    )
    assert np.max(s) < -0.119
    np.testing.assert_allclose(
        s.diagonal(axis1=2, axis2=3),
        np.broadcast_to(s0[..., None], (2, 2, 6)),
        atol=1e-12,
    )
    pooled = np.array(
        [[t.separation(a, b) for b in y.mean(axis=1)] for a in x.mean(axis=1)]
    )
    np.testing.assert_allclose(pooled, -0.16, atol=1e-12)
    for f in (0, -1):
        h = t.r.md.response(key, f)
        p = t.ap.price_coordinates(t.ap.fe.price(h["P"].diagonal().real))
        u = 0.21 * p[0] ** 2
        c = 0.005 * (p[1] ** 2 + p[3] ** 2)

        def action(arms):
            return np.einsum("ij,...ji->...", h["delayed"], arms).real

        a, b = action(x), action(y)
        products = a[:, None, :, None] * b[None, :, None, :]
        common = products.diagonal(axis1=2, axis2=3).mean(axis=-1)
        independent = products.mean(axis=(2, 3))
        np.testing.assert_allclose(common, u + c * same, atol=1e-8, rtol=0)
        np.testing.assert_allclose(independent, u, atol=1e-8, rtol=0)
        assert np.linalg.det(common) > 3e-5
        assert abs(np.linalg.det(independent)) < 1e-15
        assert np.max(abs(np.diff(a, axis=0))) < 0.054
        assert np.max(abs(np.diff(b, axis=0))) < 0.054
        assert abs(SIGNS @ common @ SIGNS - 4 * c) < 1e-8
        assert abs(SIGNS @ independent @ SIGNS) < 1e-15
        assert 4 * c > 0.00133
        anchor = t.prepare(t.ANCHOR)
        moved = np.array([anchor[np.ix_(p, p)] for p in permutations(range(3))])
        assert np.ptp(action(moved)) < 1e-12

        def coordinates(z):
            return t.r.coordinates(t.r.Q.T @ z @ t.r.Q)

        xx, yy = coordinates(x), coordinates(y)
        # Compare the angular and sign formulas on one first setting and
        # all six relative settings. The gains include the actual delays.
        for i in range(2):
            for j in range(2):
                for k in range(6):
                    angular = t.ap.field_pair(xx[i, 0], yy[j, k], a[i, 0], b[j, k])
                    assert abs(angular - products[i, j, 0, k] / s[i, j, 0, k]) < 1e-10
        expected = (u + same * c) / (3 * s0) + 2 * (u - same * c / 2) / (3 * s1)
        averaged = (products / s).mean(axis=(2, 3))
        np.testing.assert_allclose(averaged, expected, atol=1e-8, rtol=0)
        assert np.linalg.det(s0 * averaged) > 0.0002
        assert (s0 * averaged)[0, 0] - (s0 * averaged)[0, 1] > 0.006
        assert abs(SIGNS @ (independent / s0) @ SIGNS) > 0.09
        assert abs(SIGNS @ (independent / pooled) @ SIGNS) < 1e-14
