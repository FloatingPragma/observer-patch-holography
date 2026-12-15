"""Interval and raw-record controls for the positive-support test."""

import json
from itertools import combinations

import numpy as np
import sympy as sp
from flint import arb, acb, acb_mat, ctx

from . import guide_support as g


def exact(m):
    # The Gaussian dyadics use at most the six half exchanges.
    assert np.all(8 * m.real == np.rint(8 * m.real)) and np.all(
        8 * m.imag == np.rint(8 * m.imag)
    )
    return acb_mat([[acb(float(z.real), float(z.imag)) for z in row] for row in m])


def phases():
    x = sp.symbols("x")
    poly = sp.Poly.from_list([7, -96, 393, -640, 381, -32, -5], x)
    roots = poly.intervals(eps=sp.Rational(1, 10**20))
    assert len(roots) == 6
    omega, z = [arb(0)], [acb(1)]
    for (lo, hi), multiplicity in reversed(roots):
        assert multiplicity == 1
        c = (arb(int(lo.p)) / int(lo.q)).union(arb(int(hi.p)) / int(hi.q))
        omega.append(arb.pi() - 2 * c.atan())
        z.append((c - acb(0, 1)) / (c + acb(0, 1)))
    return omega, z


def test_certified_modes_and_signs():
    with ctx.workprec(160):
        omega, z = phases()
        f = exact(g.q.g.a.F)
        eye = exact(np.eye(7))
        for k in range(1, 7):
            # The simple-mode spectral projector without an eigenvector fit.
            v = eye
            for j in range(7):
                if j != k:
                    v = v * (f - eye * z[j]) / (z[k] - z[j])
            for t in range(5, 9):
                u = exact(g.q.g.f.propagator(g.q.g.a.LAYERS, 5, t))
                block = u * v * u.conjugate().transpose()
                terms = {2: arb(0), 3: arb(0), 4: arb(0)}
                for group in g.q.groups():
                    ids = [g.q.g.ALL.index(i) for i in group]
                    n = sum(block[i, i].real for i in ids)
                    h = sum(block[i, j].real for i in ids for j in ids)
                    m = len(ids)
                    d = arb(m * (m - 1)) / 7 + n - h
                    assert d > arb(9) / 1000
                    terms[m] += d / omega[k]
                    if k == 3 and m == 3:
                        assert n < arb(97) / 1000
                if k == 1:
                    assert (
                        terms[2] > arb(32) / 100
                        and terms[3] > arb(438) / 100
                        and terms[4] > arb(698) / 100
                    )
                if k == 6:
                    assert (
                        terms[2] < arb(54) / 100
                        and terms[3] < arb(405) / 1000
                        and terms[4] < arb(134) / 100
                    )


def test_weight_inequalities():
    # h2/h3 is increasing as a ratio of primitives of positive functions
    # with increasing derivative ratio. At s=2/7 it is below 5/4.
    assert 9**8 < 13**5 * 5**3
    s = sp.symbols("s", positive=True)
    assert sp.diff((1 + 3 * s) / (1 + s), s).simplify() == 2 / (1 + s) ** 2
    # Common positive reference factor h3 divided out. 0.9 h3 <= h4
    # follows from the positive polynomial in test_guide_entropy.
    assert 16**2 < 4 * 78
    r = sp.Rational(24, 5)
    assert (
        125 * (320 - r * 540) + 100 * (4380 - r * 405) + 90 * (6980 - r * 1340) > 8900
    )
    assert 6980 > r * 1340


def test_spatial_bound_and_counterexample():
    # For any subset of contributing balls, the centroid maximizes the
    # unclipped sum of kernels there. The largest allowed R is enough.
    phi = sp.sqrt(5)
    b = (1 + 1 / phi) / 2
    d = sp.diag(b / 3, b, (1 - 2 / phi) / 3)
    coords = sp.Matrix(g.q.g.f.registration()[2].tolist())
    sq = {}
    for i, j in combinations(range(7), 2):
        v = coords[:, i] - coords[:, j]
        sq[i, j] = sp.expand((v.T * d * v)[0])
    best = sp.S.Zero
    for k in range(1, 8):
        for ids in combinations(range(7), k):
            s = sum(sq[i, j] for i, j in combinations(ids, 2))
            bound = sp.radsimp(k - s / (4 * b * k)).expand()
            best = max(best, bound)
    assert best < sp.Rational(3386, 1000)
    assert 3386 * 100 < 4800 * 71 and 3386 * 8 * 100 < 4800 * 7 * 81
    # At one radius without confinement, common-scale fits exist.
    omega = g.q.g.a.modes()[0][1:]
    for t in range(5, 9):
        ratios = np.array(g.read(t)["slopes"]) / g.q.SCALE / omega
        for R in (1.01, 1.25, 1.68):
            x, c, w = g.control(R, ratios)
            assert w.min() >= -1e-14
            np.testing.assert_allclose(w.sum(0), 1, rtol=0, atol=1e-14)
            np.testing.assert_allclose(
                c * g.kernel(R, x) @ w, ratios, rtol=0, atol=1e-14
            )


def test_replay_and_reduced_entropy():
    data = json.loads(g.OUT.read_text())
    assert data == g.receipt()
    for row in data["reports"].values():
        assert row["centre_full_slope"][3] < -0.095 * g.q.SCALE
        assert row["sum_over_omega"][0] > 4.8 * row["sum_over_omega"][5]

    # Check full regional derivatives by diagonalizing the marker block
    # plus the all-1 outcome at the reference and finite offsets.
    def entropy(m):
        vals = np.r_[1 - np.trace(m).real, np.linalg.eigvalsh(m)]
        return -vals @ np.log(vals)

    ref = (np.eye(3) + np.ones((3, 3))) / 14
    modes = g.q.g.still_map()[1]
    for t in range(5, 9):
        u = g.q.g.f.propagator(g.q.g.a.LAYERS, 5, t)
        h = 2**-19
        for k in range(1, 7):
            tangent = (u @ (modes[k] - modes[0]) @ u.conj().T)[1:4, 1:4]
            fd = (entropy(ref + h * tangent) - entropy(ref - h * tangent)) / (2 * h)
            assert (
                abs(fd - data["reports"][str(t)]["centre_full_slope"][k] / g.q.SCALE)
                < 1e-8
            )
