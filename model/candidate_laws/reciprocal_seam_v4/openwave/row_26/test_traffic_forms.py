"""Replay the counting histories as projected complex amplitudes."""

from fractions import Fraction
import json

import numpy as np

from . import traffic_forms as t


def test_exact_traffic():
    saved = json.loads(t.OUT.read_bytes())
    assert json.loads(json.dumps(t.report())) == saved
    assert saved["cosine_direct_rank"] == 18
    assert saved["ranks"]["both"] == dict(
        signed_through_two=18, signed_three=41, unsigned_through_three=38
    )
    for label, sign in (("G_only", 0), ("opposite", -1), ("same", 1)):
        a, b = map(Fraction, saved["controls"][label]["switch_slopes"])
        assert a > 0 and b == sign * a
    z = saved["controls"]["G_only"]["held_no_net_change_slopes"]
    assert -1.59e-5 < float(Fraction(z["GHI_2"])) < -1.58e-5


def test_direct_count():
    # Obtain a steady probe with both sine and cosine components directly
    # from a complex unitary in an orthonormal basis of the singlets.
    n = t.n
    w, words, *_ = n.basis()
    q, r = np.linalg.qr(w.astype(complex))
    lookup = {tuple(x): j for j, x in enumerate(words)}
    indices = []
    for turn in n.VISITS:
        p = list(range(9))
        i, j = map(n.LABELS.index, turn)
        p[i], p[j] = p[j], p[i]
        indices.append([lookup[tuple(x)] for x in words[:, p]])

    def advance(x):
        for rows in indices:
            x = (x + 1j * x[rows]) / np.sqrt(2)
        return x

    u = q.conj().T @ advance(q)
    ref, _, denom = n.preparation()
    h = (
        r
        @ (np.asarray(ref[0] + 1j * ref[1], complex) / float(denom))
        @ np.linalg.inv(r)
    )
    dial = np.zeros(42)
    dial[0], dial[1], dial[2], dial[-1] = 1, 0.014, -0.022, 0.018
    for j, a, e in [(1, 1, 1), (2, 1, -1j), (41, 21, -1j)]:
        v = e * np.linalg.matrix_power(u, a)
        v = (v + v.conj().T) / 2
        h += dial[j] * (v - np.trace(v) / 42 * np.eye(42))
    source = q @ np.linalg.cholesky(h / 42)
    for trip in n.REGIONS:
        g = (words[:, [n.LABELS.index(x) for x in trip]] == 2).sum(axis=1)
        for policy in [(1,), (2, 3), (1, 2, 3)]:
            counts, _ = t.tables(trip, policy)
            psi = source.copy()
            marks = (0, *policy)
            path = (3, *([2] * (len(policy) - 1)), 3)
            for k in range(1 + policy[-1]):
                if k:
                    psi = advance(psi)
                if k in marks:
                    psi[g != path[marks.index(k)]] = 0
            predicted = np.asarray(counts[path], float) @ dial
            assert abs(np.linalg.norm(psi) ** 2 - predicted) < 1e-13 and predicted > 0


def test_transfer_conventions():
    for end in t.n.REGIONS:
        counts, flux = t.tables(end, (1,))
        assert set(flux) == {(-1,), (0,), (1,)}
        for direction in (1, -1):
            assert not any(flux[direction,][t.COS])
        np.testing.assert_array_equal(flux[1,][0], flux[-1,][0])
        assert all(abs(p - q) <= 1 for p, q in counts)
        # Final net gain of two is possible only after skipping an observer mark.
        assert (2,) in t.tables(end, (2,))[1]
        assert all(max(map(abs, p)) <= 1 for p in t.tables(end, (1, 2, 3))[1])
