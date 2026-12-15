"""What can one mode report supply to seven overlapping entropy registers?"""

from itertools import combinations, product

import numpy as np
import sympy as sp
from flint import arb, ctx

from . import branch_meter as meter
from . import guide_support as survey
from . import test_edge_work as proof
from . import test_guide_support as spectral


def test_all_nonnegative_contact_profiles():
    with ctx.workprec(128):
        phases, cores = proof.enclose(2048)
        w = [arb(0), *phases]
        c = [arb(0), *cores]
        a = [(p - 2 * x) / 4 for p, x in zip(w, c, strict=True)]
        assert all(x > 0 for x in c[1:] + a[1:])
        # The mixing fractions at which two targets agree are all separate.
        roots = []
        for i, j in combinations(range(7), 2):
            assert w[i] < w[j]
            if c[i] < c[j] and a[i] < a[j]:
                continue
            assert c[i] > c[j] or a[i] > a[j]
            x = (c[i] - c[j]) / (c[i] - c[j] + a[j] - a[i])
            assert 0 < x < 1 and all(x < y or y < x for y in roots)
            roots.append(x)
        assert len(roots) == 5
        for quad in combinations(range(7), 4):
            # Some triple witnesses that the four (frequency,core) points
            # cannot lie on any affine line, even leaving the intercept free.
            assert any(
                abs((w[j] - w[i]) * (c[k] - c[i]) - (w[k] - w[i]) * (c[j] - c[i]))
                > arb(8) / 100
                for i, j, k in combinations(quad, 3)
            )
        assert (
            min(abs(a[i] - a[j]) for i, j in combinations(range(7), 2)) > arb(3) / 1000
        )
        assert a[3] > a[4] and a[5] > a[6]
        assert a[6] > 8 * a[1] and c[6] > 8 * c[1]

        # Transfer probability from mode 2 to 1. Give each radius its own gain.
        d = arb(5) / 4 + 1 / arb(5).sqrt()
        delta_c, delta_a = c[1] - c[2], a[1] - a[2]
        ratio = -delta_c / (2 * delta_a)
        crossover = ((d - ratio / 4) / (1 - ratio)).sqrt()
        assert arb(146) / 100 < crossover < arb(148) / 100
        assert 2 * arb(21) / 25 * delta_c > arb(144) / 1000
        assert (
            2 * arb(8) / 9 * delta_c + 4 * (1 - 4 * d / 9) * delta_a < -arb(18) / 1000
        )


def test_midpoint_geometry():
    b = (1 + 1 / sp.sqrt(5)) / 2
    metric = sp.diag(b / 3, b, (1 - 2 / sp.sqrt(5)) / 3)
    coords = sp.Matrix(meter.r.g.f.registration()[2].tolist())
    names = meter.r.g.ALL
    for i in range(7):
        near = []
        own = []
        for edge in meter.ew.a.EDGES:
            j, k = map(names.index, edge)
            diff = coords[:, i] - (coords[:, j] + coords[:, k]) / 2
            d2 = sp.expand((diff.T * metric * diff)[0])
            if i in (j, k):
                assert d2 == sp.Rational(1, 4)
                own.append(int("C" in edge))
            elif sp.simplify(d2 - sp.Rational(5, 4) - 1 / sp.sqrt(5)) == 0:
                near.append(int("C" in edge))
            else:
                assert d2 > 4 * b
        assert (sorted(own), sorted(near)) == (
            ([1, 1], [0, 0, 0, 0])
            if names[i] == "C"
            else ([0, 0, 1], [1])
            if names[i] in "BD"
            else ([0], [0, 1])
        )


def test_supplied_one_bit_on_a_single_temporal_trial():
    # Simulate the same extraction at A, never a different draw for each region.
    omega, v, _ = meter.r.g.a.modes()
    rows, _ = meter.extract(0, 82)
    assert meter.minimum(rows) > 0.5
    modes = rows @ v
    hits = np.array([meter.outcomes(rows, np.outer(u, u.conj()), v) for u in modes.T])
    np.testing.assert_allclose(
        hits, np.c_[0.5 * np.eye(7), np.full(7, 0.5)], atol=1e-13, rtol=0
    )
    p = np.exp(-omega)
    p /= p.sum()
    groups = meter.ew.regions.groups()
    names = meter.r.g.ALL
    incidence = np.array([[int(x in h) for x in names] for h in groups])
    assert round(np.linalg.det(incidence)) == 3
    chart = survey.chart()
    pts = np.stack(
        [
            (chart[:, names.index(u)] + chart[:, names.index(v)]) / 2
            for u, v in meter.ew.a.EDGES
        ],
        axis=1,
    )
    goal = survey.kernel(1.25, pts) @ meter.ew.integrate()
    parts = np.linalg.solve(incidence, goal)
    bit = 0.25 + 0.5 * (parts - (parts @ p)[:, None])
    assert bit.min() > 0.21 and bit.max() < 0.69
    # On a miss all holders receive M. On a hit one chosen holder gets
    # the bit and the other six record a blank.
    words = ["M" * 7] + ["." * i + b + "." * (6 - i) for i in range(7) for b in "01"]
    channel = np.stack([1 - bit, bit], axis=1).reshape(14, 7).T / 7
    trials = np.c_[hits[:, -1], hits[:, :7] @ channel]
    np.testing.assert_allclose(trials.sum(axis=1), 1, atol=1e-13, rtol=0)
    for h, t in zip(groups, goal, strict=True):
        local = ["".join(a[names.index(i)] for i in h) for a in words]
        q = trials @ np.array([[a == b for b in sorted(set(local))] for a in local])
        slopes = -(q - q[0]) @ np.log(p @ q)
        np.testing.assert_allclose(slopes, np.log(3) * t / 28, atol=1e-13, rtol=0)


def test_held_injections_at_all_rim_cuts():
    with ctx.workprec(160):
        omega, z = spectral.phases()
        p = [(-w).exp() for w in omega]
        p = np.array(p) / sum(p)
        eye = spectral.exact(np.eye(7))
        f = spectral.exact(meter.F)
        modes = []
        for i, x in enumerate(z):
            projector = eye
            for j, y in enumerate(z):
                if i != j:
                    projector = projector * (f - eye * y) / (x - y)
            modes.append(projector)

        def signs(rho):
            # Sum out A,E,F,G. Only real coherences between B,C,D remain.
            return [
                (
                    1
                    + 2
                    * sum(
                        word[a] * word[b] * rho[1 + a, 1 + b].real
                        for a, b in combinations(range(3), 2)
                    )
                )
                / 8
                for word in product((-1, 1), repeat=3)
            ]

        records = {}
        for cut in product((9, 10), range(3), range(3)):
            u = spectral.exact(meter.r.cut(*cut))
            bank = np.array([signs(u * m * u.conjugate().transpose()) for m in modes])
            records[cut] = p @ bank, bank - bank[0]
        # One box covers every fixed unannounced mixture of cuts. If announced,
        # the slopes instead average with the individual reference laws.
        box = records[9, 0, 0][0].copy()
        for ref, _ in records.values():
            box = np.array([a.union(b) for a, b in zip(box, ref, strict=True)])
        for cut, (ref, delta) in records.items():
            for base in (ref, box):
                assert min(base) > arb(1) / 10
                slopes = -delta @ np.array([a.log() for a in base])
                assert slopes[1] > arb(595) / 10000
                assert 0 < slopes[6] < arb(1556) / 10000
            if cut in ((9, 0, 0), (9, 1, 1)):
                diff = -(delta[1] - delta[2]) @ np.array([a.log() for a in ref])
                target = 27774877 if cut == (9, 0, 0) else -10369426
                assert abs(diff * 10**9 - target) < 1
        assert 1556 / 595 < 2.63
