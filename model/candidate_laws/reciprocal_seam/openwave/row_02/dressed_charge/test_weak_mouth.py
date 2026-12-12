"""Cross-check the current through actual exchanged words and the full rotation group."""

from itertools import permutations
from math import sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_mouth as t


def test_equal_angular_shape_for_all_three_prices_and_all_port_pairs():
    q, geometry = t.geometry()
    np.testing.assert_allclose(q@q, q, atol=1e-14)
    assert abs(q.trace()-4) < 1e-13
    np.testing.assert_allclose(q[:3, :3], np.diag([1/6, 1/6, 0]), atol=1e-14)
    u, r, axis = t.m.slow()
    slow = np.array([t.m.p.reference(0), (u-r)/sqrt(2), axis])
    raw = np.hstack([t.m.w.source(i, slow.T) for i in range(12)])
    h, odd, quartet = t.f.s.chamber()
    col = odd@raw
    col -= quartet@col
    energies, weights = t.f.delivery()
    for k, x in enumerate(energies):
        v = col.copy()
        for y in energies:
            if x != y:
                v = (h@v-y*v)/(x-y)
        np.testing.assert_allclose(h@v, x*v, atol=2e-13)
        np.testing.assert_allclose(v.T@v, 6*weights[k]*27648*q, atol=2e-14)
    assert np.linalg.matrix_rank(geometry, tol=1e-12) == 2
    for i in range(12):
        for j in range(12):
            work = t.operators(i, j)[0]
            transfer = 2*work[::4, 1::4]
            root = np.sqrt(weights*27648)
            np.testing.assert_allclose(transfer, geometry[i, j]*np.outer(root, root),
                                       rtol=0., atol=3e-15)
    assert abs(geometry[4, 4]+geometry[4, 8]) < 1e-14
    np.testing.assert_allclose(geometry[[0, 3, 9, 10]], 0., atol=1e-15)


def direct(i, j, incoming, half):
    # Build full A,B words with fixed spectator states H,Z. Track the
    # swapped ket even when it leaves the six-dimensional chamber space.
    states, coeff = t.words()
    keys = {tuple(x): a for a, x in enumerate(states)}

    def replaced(slot):
        indices = []
        for word in states:
            row = []
            for label in range(4):
                copy = word.copy()
                copy[slot] = label
                row.append(keys.get(tuple(copy), -1))
            indices.append(row)
        return np.array(indices)

    p, q = states[:, i], states[:, j]
    dest_a = replaced(i)[:, q]
    dest_b = replaced(j)[:, p].T
    valid = (dest_a >= 0) & (dest_b >= 0)
    # Excess at B and after swapping. All four values of the bit are used.
    n = t.NEGATIVE[states].sum(axis=1)-1
    change = t.NEGATIVE[p, None]-t.NEGATIVE[q]
    angle = np.pi/(8 if half else 4)
    c, d = np.cos(angle), np.sin(angle)
    out = np.zeros(3)
    orders = {}
    for k in range(3):
        for order in permutations(range(4)):
            a, b, h, z = [x if x < 3 else x+k for x in order]
            sign = round(np.linalg.det(np.eye(4)[list(order)]))
            matrix = orders.setdefault((h, z), np.zeros((6, 6), complex))
            matrix[a, b] += sign*incoming[4*k+order.index(3)]/sqrt(6)
    for block in orders.values():
        psi = coeff@block@coeff.T
        moved = np.where(valid, psi[dest_a, dest_b], 0.)
        outside = abs(psi)**2*(~valid)
        out[0] += (np.linalg.norm(psi-moved)**2+outside.sum())/4
        for sign, k in [(1, 1), (-1, 2)]:
            p0 = abs(c*psi+sign*1j*d*moved)**2
            out[k] += ((p0*(1+n)).sum()+d*d*(outside*(1+n+change)).sum())/3
    return out


def test_direct_exchange_including_inventory_changes_and_angular_coherence():
    rng = np.random.default_rng(128)
    x = rng.normal(size=12)+1j*rng.normal(size=12)
    x /= np.linalg.norm(x)
    for pair, half in [((4, 8), False), ((1, 6), True)]:
        actual = direct(*pair, x, half)
        prediction = t.probabilities(np.outer(x, x.conj()), pair, 1, half)
        np.testing.assert_allclose(prediction, actual, rtol=0., atol=1e-13)


def test_same_timing_including_off_resonance_and_all_four_neutral_windows():
    y = t.f.neutral()[0]
    x = t.f.delivery()[0]
    v = t.amplitudes().reshape(16, 16, 3, 4)
    np.testing.assert_allclose(abs(v.transpose(2, 0, 1, 3))**2*t.f.neutral()[1][None, :, :, None],
                               t.f.response(), rtol=1e-12, atol=1e-25)
    for bill, line in zip(t.BILLS, [0, 1, 1, 2], strict=True):
        rate, rho = t.prepared(bill)
        assert rate > 2e-12 and abs(rho.trace()-1) < 1e-13
        assert np.linalg.eigvalsh(rho).min() > -1e-14
        assert abs(bill[0]-bill[1]-(x[line]-t.f.a.prices()[0])*t.f.s.N/(4*np.pi)) < 1
        for i in bill:
            assert min(abs(i-y*t.f.s.N/(4*np.pi))) < .5
        assert rho.diagonal().reshape(3, 4)[line].real.sum() > 1-1e-10


def test_two_independent_estimates_reject_any_common_affine_fit():
    data = t.run()
    for k, bill in enumerate(data["bills"]):
        _, rho = t.prepared(bill["centres"])
        for row in bill["readings"]:
            assert len(row["counts"]) == 6 and all(sum(x) == t.TRIALS for x in row["counts"])
            if row["copied"] or row["ports"] in t.MOUTHS[2:]:
                target = 0.
            else:
                work = t.operators(*row["ports"])[0]
                cross = work[::4, 1::4]*rho[1::4, ::4].T
                target = 2*cross.real.sum()
            for field in ("work", "current"):
                lo, hi = row[field]
                assert lo < target < hi
        a, b = data["loss"][k]
        assert a < t.f.delivery()[0][[0, 1, 1, 2][k]]-t.f.a.prices()[0] < b
    assert data["loss"][0][1] <= 2.040 and data["loss"][3][1] <= 5.203
    assert min(row[0] for row in data["loss"][1:3]) >= 2.997
    for lo, hi in data["ratios"]:
        assert .434 < lo < hi < .442
    for field in ("work", "current"):
        low, middle, another, high = data[field]["inverse"]
        assert low[0] >= 300 and max(middle[1], another[1]) <= 1600 and high[0] >= 60000
        for lo, hi in data[field]["ratios"]:
            assert 0 < lo < hi < .025
            assert hi < min(r[0] for r in data["ratios"])
    lo, hi = data["half"]["current"]
    assert -.00181 < lo < hi < -.00180
