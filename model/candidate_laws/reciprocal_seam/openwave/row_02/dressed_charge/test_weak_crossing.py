"""An independent contraction retaining all two-mouth histories and their electric kicks."""

from math import sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_crossing as c
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_weak_pair_words import full_words

w = c.w


def test_preparation_and_complete_transfer():
    assert c.opening() == -1.5
    assert c.pair.passage.GATES[0] == (c.o.A, 8, c.o.B, 10)
    # Present logical 0 to each of the two physical openings.
    group = w.ob.marker.geometry()[1][::2]
    for x in (8, 10):
        assert len([r for r in group if r[0] == x]) == 5
    # In a controlled exchange of all 12 slots the total flux update
    # depends on the inventories only, not the detailed ordering.
    for left in c.LABELS:
        for right in c.LABELS:
            a = c.swap_term(left, right, c.opening())
            b = c.swap_term(a.left, a.right, a.flux)
            assert a.flux == c.opening()+3*((left in (5, 6))-(right in (5, 6)))
            assert (b.left, b.right, b.flux) == (left, right, c.opening())
    weights, held, transfer = c.contact()
    assert abs(sum(held)-1) < 1e-14
    np.testing.assert_allclose(weights.sum(axis=0), 1, atol=1e-12)
    factor = 7*sqrt(2)/10
    np.testing.assert_allclose(transfer, [121/1920, 11/384*(1+factor),
                                          11/384*(1-factor), 0.], atol=1e-14)


def reduced():
    """Environment trace. Index a row by the eleven untouched stock labels."""
    words, states = c.columns()
    held = full_words(w.ob.WORDS)
    words = np.array(c.LABELS)[words]
    r = np.repeat(c.pair.lines(0)[0], 252)/sqrt(252)
    all_words = np.vstack((words, held))
    _, key = np.unique(all_words[:, 1:]@(7**np.arange(11, dtype=np.int64)), return_inverse=True)
    mouth = np.searchsorted(c.LABELS, all_words[:, 0])
    def overlaps(t):
        # Four by four blocks for the two possible local preparations.
        mat = np.zeros((2, 4, len(all_words)))
        n = len(words)
        mat[0, mouth[:n], key[:n]] = states[:, t]
        mat[1, mouth[n:], key[n:]] = r
        return np.einsum("aik,bjk->abij", mat, mat)
    return overlaps


def test_full_odd_and_charge_counts_including_other_sectors():
    weights, blank, transfer = c.contact()
    reduced_at = reduced()
    swap = np.eye(16).reshape(4, 4, 4, 4).swapaxes(0, 1).reshape(16, 16)
    number = np.array([0, 0, 1, 1])
    kick = (number[:, None]-number).ravel()
    for k in range(4):
        t = reduced_at(k)
        diag = weights[:, k]@blank
        # The two unobserved inputs have different fields. Retain the field
        # coordinate through the signed swap, then group by the final cut.
        rates = c.shifts(weights[:, k], blank, c.opening())
        for phase in (1, -1, 1j, -1j, .5+1j*sqrt(3)/2):
            final = np.zeros(4, dtype=complex)
            signed = 0j
            for i, x in enumerate((1, phase)):
                for j, y in enumerate((1, phase)):
                    rho = x*y.conjugate()*np.kron(t[i, j], t[1-i, 1-j])/2
                    signed += np.sum(rho*swap*(i+kick[:, None] == j))
                    for shift in range(-1, 3):
                        paths = [np.eye(16)*(idx == shift)+1j*swap*(idx+kick == shift)
                                 for idx in (i, j)]
                        final[shift+1] += np.trace(paths[0]@rho@paths[1].conj().T)/2
            np.testing.assert_allclose(signed, diag+transfer[k]*phase.real, atol=1e-12)
            np.testing.assert_allclose(final, c.charge(rates, transfer[k], phase.imag), atol=1e-12)


def test_current_and_independent_meter():
    report = c.run()
    _, _, true = c.contact()
    for name, p in zip(c.TAG, true, strict=True):
        bank = report["banks"][name]
        assert sum(bank["full"]) == c.N
        assert all(sum(counts) == c.N for counts in bank["pointer"])
        assert abs(bank["full"][-1]/c.N-p*p) < c.RADIUS
        assert (bank["source"] > 0) == (name != "orthogonal")
        for low, high in (bank["current"], bank["curvature"]):
            assert low < p/2 < high
        low, high = bank["control"][1]
        assert low < 0 < high
    assert report["banks"]["orthogonal"]["inverse"] is None
    a, b = report["lower_pushes"]
    assert 0 < b["rest"][1] < a["rest"][0]
    for row, ratio in ((a, 1+sqrt(7)/2), (b, (1+sqrt(5))/2)):
        assert row["rest"][0] < true[1]/2*ratio < row["rest"][1]
    for first, last in report["squared_speed"].values():
        assert .60 < first[0] < first[1] < .63
        assert .0004 < last[0] < last[1] < .0005
