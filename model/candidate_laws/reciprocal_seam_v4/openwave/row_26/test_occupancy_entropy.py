"""Interval checks and terminal position reports on all 18 B,C,D appointments."""

from itertools import product

from flint import arb, ctx
import numpy as np

from . import rim_clock as rim
from .test_guide_support import exact, phases


def test_stationary_position_bounds():
    with ctx.workprec(160):
        omega, z = phases()
        eye = exact(np.eye(7))
        f = exact(rim.g.a.F)
        modes = []
        for k, x in enumerate(z):
            p = eye
            for j, y in enumerate(z):
                if k != j:
                    p = p * (f - eye * y) / (x - y)
            modes.append(p)
        assert all(omega[j] < omega[j + 1] for j in range(6))
        unit = arb(1) / 7
        assert (3 * unit - arb(97) / 1000) * arb(4).log() > arb(459) / 1000
        assert (3 * unit - arb(97) / 1000) * (arb(4) / 3).log() > arb(95) / 1000
        assert (arb(95) / 1000) * (arb(4) / 3).log() > arb(27) / 1000
        weights = np.array([(-w).exp() for w in omega])
        weights /= sum(weights)
        for cut in product((9, 10), range(3), range(3)):
            u = exact(rim.cut(*cut))
            populations = []
            for p in modes:
                q = u * p * u.conjugate().transpose()
                populations.append([q[i, i].real for i in (1, 2, 3)])
            n = np.array(populations)
            for row in n.T:
                assert abs(row[0] - unit) < arb("1e-14")
                assert abs(sum(row) - 1) < arb("1e-14")
                for j in range(1, 6):
                    assert sum(row[1 : j + 1]) - j * unit < -arb(11) / 1000
                assert row[3] - unit < -arb(98) / 1000
                assert row[6] - unit > arb(95) / 1000
            assert sum(n[3]) < arb(97) / 1000
            ref = weights @ n
            outside = 1 - sum(ref)
            assert abs(outside - arb(".68265187")) < arb("1e-8")
            for k, four, two in ((3, -617912, -254136), (6, 676240, 277467)):
                delta = n[k] - unit
                slope = sum(
                    d * (outside / r).log() for d, r in zip(delta, ref, strict=True)
                )
                binary = sum(delta) * (outside / sum(ref)).log()
                assert abs(slope * 10**6 - four) < arb(1) / 2
                assert abs(binary * 10**6 - two) < arb(1) / 2


def test_actual_position_reports_and_control():
    # Apply the three projective tests in chronological order, with no selection.
    omega, v, _ = rim.g.a.modes()
    ref = np.exp(-omega)
    ref /= ref.sum()
    for t, i, j in product((9, 10), range(3), range(3)):
        stops = rim.stops(t, i, j)
        branches = {(): v.copy()}
        for count in range(6, max(stops) + 1):
            for edge in ("CD BF", "DE AB", "DG", "BC")[(count - 6) % 4].split():
                a, b = map("ABCDEFG".index, edge)
                for w in branches.values():
                    w[[a, b]] = (w[[a, b]] + 1j * w[[b, a]]) / (1 + 1j)
            for site, stop in enumerate(stops, 1):
                if count != stop:
                    continue
                for record, w in list(branches.items()):
                    yes = np.zeros_like(w)
                    yes[site] = w[site]
                    w[site] = 0
                    branches[record + (site,)] = yes
        probs = {word: (abs(w) ** 2).sum(axis=0) for word, w in branches.items()}
        assert all(not p.any() for word, p in probs.items() if len(word) > 1)
        local = np.array([probs[(site,)] for site in (1, 2, 3)])
        np.testing.assert_allclose(local, abs(v[1:4]) ** 2, atol=2e-13, rtol=0)
        np.testing.assert_allclose(local.sum(axis=0) + probs[()], 1, atol=2e-13)
        # An equal exchange of modal weight, with no lottery over positions.
        for k, direction in ((3, -1), (6, 1)):
            change = (np.eye(7)[k] - np.eye(7)[0]) / 128
            assert np.min(ref - abs(change)) > 0
            for n in (local, local.sum(axis=0, keepdims=True)):
                rates = np.vstack([n, probs[()]])
                pair = rates @ np.stack((ref - change, ref + change)).T
                h = -(pair * np.log(pair)).sum(axis=0)
                assert direction * (h[1] - h[0]) > 0.0039
