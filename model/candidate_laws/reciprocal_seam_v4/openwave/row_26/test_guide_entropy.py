"""Region calibration, action-sign certificate and conditional flat-kernel obstruction."""

import json
from itertools import product
from math import log

from flint import arb, ctx
import numpy as np
import sympy as sp

from . import guide_entropy as q


def test_all_sign_words_on_steady_launches():
    data = json.loads(q.OUT.read_bytes())
    assert data == q.receipt()
    actual = q.g.f.detector(z=0, angles=np.zeros(7))
    for name, rho, steady in q.g.cases():
        if not steady:
            continue
        for when, table in zip(range(5, 9), data["words_unmixed"][name], strict=True):
            u = q.g.f.propagator(q.g.a.LAYERS, 5, when)
            vals = np.einsum(
                "si,ij,sj->s", actual, u @ rho @ u.conj().T, actual.conj()
            ).real
            np.testing.assert_allclose(
                vals, np.array(table) / 14336, rtol=0, atol=1e-14
            )
            assert min(table) > 0 and sum(table) == 14336


def density_slopes(tangent, group, r):
    # Regional block containing one marker plus the distinct all-1 record.
    ids = [q.g.ALL.index(c) for c in group]
    m = len(ids)
    ref = np.zeros((m + 1, m + 1))
    ref[0, 0] = (7 - m) / 7
    ref[1:, 1:] = ((1 - r) * np.eye(m) + r) / 7
    delta = np.zeros((2, m + 1, m + 1), complex)
    delta[:, 1:, 1:] = tangent[:, ids, :][:, :, ids] / 7
    lam, v = np.linalg.eigh(ref)
    return -np.einsum("ij,tji->t", (v * np.log(lam)) @ v.T, delta).real


def test_region_sums_and_all_sizes():
    ref = np.ones((7, 7))
    for when in range(5, 9):
        u = q.g.f.propagator(q.g.a.LAYERS, 5, when)
        np.testing.assert_array_equal(u @ ref @ u.conj().T, ref)
        tangent = u @ q.g.directions() @ u.conj().T
        totals = []
        # Exact sum of all pair-odd slopes times seven for each region.
        for group in q.groups():
            idx = [q.g.ALL.index(c) for c in group]
            block = tangent[:, idx, :][:, :, idx]
            assert not block.diagonal(axis1=1, axis2=2).any()
            totals.append(-block.real.sum((1, 2)) / 2)
        totals = np.stack(totals)
        p = int(when in (6, 7))
        np.testing.assert_array_equal(totals[[0, 4, 5, 6]].sum(0), [0, 2 - p])
        np.testing.assert_array_equal(totals[[1, 3]], [[1, 2], [1, 2]])
        np.testing.assert_array_equal(totals[2], [2, 2 * p])
        for r in (0, 1 / 8, 1 / 2, 11 / 12):
            s = 2 * r / 7
            h = {
                2: log((1 + s) / (1 - s)) / 2,
                3: log((1 + 3 * s) / (1 - s)) / 4,
                4: log((1 + 6 * s) / (1 - 2 * s)) / 8,
            }
            scaled = np.array([2 * h[len(group)] / 7 for group in q.groups()])
            np.testing.assert_allclose(
                q.slopes(when, r), scaled[:, None] * totals, rtol=0, atol=2e-15
            )

            for group, total in zip(q.groups(), totals, strict=True):
                m = len(group)
                k = log((1 + (m - 1) * r) / (1 - r)) / m
                np.testing.assert_allclose(
                    density_slopes(tangent, group, r),
                    2 * k * total / 7,
                    rtol=0,
                    atol=1e-14,
                )


def check_density_crossing(dx, dy):
    k2, k3, k4 = [arb(m + 1).log() / m for m in range(2, 5)]
    assert k2 / k3 < 1.19 and 0.87 < k4 / k3 < 0.88
    assert -6 * 0.87 + 4.5 + 1.5 * 1.19 / 4 < 0

    def weighted(t):
        u, v, w = 1 - t - t * t, 1 - 3 * t, 1 - 2 * t + 2 * t * t
        return (2 * k4 * v + 2 * k3 * w) * 2 / 7, (
            4 * k4 * v + 2 * k3 * w + k2 * u
        ) * 2 / 7

    def det(t):
        a, b = weighted(t)
        return a * dy - b * dx

    left = arb("0.50155951125")
    right = arb("0.50155951126")
    assert det(left) > 0 and det(right) < 0
    t = left.union(right)
    x, y = weighted(t)
    assert x > 0 and y < 0
    assert 33.30039 < x / (dx * (1 - 4 * t * t)) < 33.30040


def test_action_in_separate_cones():
    # The exact pencil polynomial is also checked against the turns in
    # test_edge_action.py. Each root is cot(omega/2) on the chosen branch.
    x = sp.symbols("x")
    poly = sp.Poly.from_list([7, -96, 393, -640, 381, -32, -5], x)
    roots = poly.intervals(eps=sp.Rational(1, 10**17))
    assert len(roots) == 6
    with ctx.workprec(140):
        dx, dy = arb(0), arb(0)
        for (a, b), mult in roots:
            assert mult == 1
            c = (arb(int(a.p)) / int(a.q)).union(arb(int(b.p)) / int(b.q))
            wt = arb.pi() - 2 * c.atan()
            vec = [arb(1)]
            for j in (1, 2, 3):
                vec.extend([(j * wt).cos(), -(j * wt).sin()])
            hx, hy = [
                sum(int(k) * v for k, v in zip(row, vec, strict=True))
                for row in q.g.HIDDEN
            ]
            dx += wt * hx / 7
            dy += wt * hy / 7
        assert -0.077 < dx < -0.076 and 0.294 < dy < 0.295
        assert 2 * dx - dy < -0.44 and 4 * dx + dy < -0.012
        check_density_crossing(dx, dy)
        np.testing.assert_allclose(
            q.response(), [float(dx), float(dy)], rtol=0, atol=1e-12
        )


def test_kernel_identity_and_bounds():
    # Distances in the supplied chart. Only one-step neighbours are inside.
    x = q.g.f.registration()[2]
    b = (1 + 1 / sp.sqrt(5)) / 2
    metric = sp.diag(b / 3, b, (1 - 2 / sp.sqrt(5)) / 3)
    vertices = sp.Matrix(x.tolist())
    adj = sp.zeros(7, 7)
    for i, j in product(range(7), repeat=2):
        if i == j:
            continue
        d = vertices[:, i] - vertices[:, j]
        sq = sp.simplify((d.T * metric * d)[0])
        if q.g.ALL[i] in q.groups()[j]:
            assert sq == 1
            adj[i, j] = 1
        else:
            assert sq >= 4 * b
    s, t = sp.symbols("s t", real=True)
    u, v, w = 1 - t - t * t, 1 - 3 * t, 1 - 2 * t + 2 * t * t
    weights = sp.Matrix([u, v, w, v, u, u, u])
    assert ((sp.eye(7) + t * adj) * weights).expand() == (1 - 4 * t * t) * sp.ones(7, 1)
    assert (sp.eye(7) + t * adj).det().expand() == (
        (1 - 4 * t * t) * (1 - 2 * t * t)
    ).expand()
    assert sp.expand(4 * w - 3 * u) == 1 - 5 * t + 11 * t * t
    assert 5**2 < 4 * 11
    # Cross-multiplied derivative bounds h'_2 <= 13 h'_3/9 and
    # h'_4 >= .9 h'_3 for 0 <= s <= 2/7.
    assert sp.expand(13 * (1 + s) - 9 * (1 + 3 * s)) == 4 - 14 * s
    assert (
        sp.expand(10 * (1 + 3 * s) * (1 - s) - 9 * (1 + 6 * s) * (1 - 2 * s))
        == 1 - 16 * s + 78 * s * s
    )
    assert 16**2 < 4 * 78
    assert sp.expand(18 * w - 13 * u) == 5 - 23 * t + 49 * t * t
    assert 23**2 < 4 * 49 * (5 - 2)
    # For t >= 1/2 the normalized upper bound for 4X+Y is
    # maximal at 1/2, even with all stops concentrated at 6 or 7.
    assert -36 * sp.Rational(9, 10) + 10 * sp.Rational(2, 3) < 0
    for p in (0, 1):
        assert -6 * sp.Rational(9, 10) + 4 + p + (2 - p) * sp.Rational(
            13, 36
        ) <= -sp.Rational(7, 180)
