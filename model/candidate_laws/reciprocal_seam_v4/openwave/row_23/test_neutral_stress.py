"""Check the pressure identities, calibrated range and held terminal response."""

import json

from flint import fmpz_mat
import numpy as np

from ...dynamics import Sector
from . import neutral_stress as ns

n = ns.nb


def test_two_cut_profile_forced_by_trace():
    # Unknown differences at each phase: six energies then five link currents.
    # Fixed local trace identifies each pressure difference with its energy.
    rows = []
    phases = np.eye(22, dtype=int).reshape(2, 11, 22)
    for here, other in ((phases[0], phases[1]), (phases[1], phases[0])):
        d, j = here[:6], here[6:]
        rows.extend(other[:6] - d + np.diff(j, axis=0, prepend=0, append=0))
        rows.extend(j - other[6:] + np.diff(d, axis=0))
    assert fmpz_mat(np.array(rows).tolist()).rank() == 21
    rows.append(sum(phases[0, :6]))
    assert fmpz_mat(np.array(rows).tolist()).rank() == 22

    # A trace-changing redistribution escapes even a first-moment constraint.
    shift = np.array([0, -1, 1, 1, -1, 0])
    assert shift.sum() == shift @ np.arange(6) == 0


def test_boost_and_pressure():
    assert ns.receipt() == json.loads(ns.OUT.read_text())
    assert [ns.check(i) for i in (1, 0)] == [3, 2]
    for parity, gate in ((0, n.A), (1, n.B)):
        q, current, h = ns.frame(parity)
        q1, j1, h1 = [n.pull(gate, a) for a in ns.frame(1 - parity)]
        moment = sum(i * (y - x) for i, (x, y) in enumerate(zip(q, q1, strict=True)))
        assert not np.any(moment - sum(current))
        assert not np.any(sum(j1) - sum(current) - h1[0] + h1[-1])
        for k in range(4):
            a, b = (k, k + 1) if k % 2 == parity else (k + 1, k)
            sa, sb = n.ID - 2 * n.P[a], n.ID - 2 * n.P[b]
            far = n.pull(sa, n.P[b])
            exact = far + 0.5j * (sa @ sb - sb @ sa)
            np.testing.assert_array_equal(exact, h[k + 1])
            for value in (-0.5, 0, 1.5):
                assert np.min(abs(np.linalg.eigvalsh(h[k + 1]) - value)) < 1e-12


def test_exact_code_and_undetected_complement():
    def restrict(operator):
        return n.pull(ns.CODE, operator)

    p0 = restrict(ns.letter(3))
    p2 = restrict(n.pull(n.F, ns.letter(3)))
    p3 = restrict(n.pull(n.B @ n.F, ns.letter(3)))
    ident = np.eye(2)
    _, j, h = ns.frame(1)
    assert n.flat([ident, p0, p2, p3], 8).rank() == 4
    assert not np.any(restrict(j[2]) - p0 - 4 * p2 + 3.5 * ident)
    assert not np.any(restrict(n.Q) - 7 * ident - p0 - 4 * p2 + 8 * p3)
    actual = restrict(n.pull(n.F @ n.F, ns.letter(1)))
    assert not np.any(actual - ident / 8 - 9 * p0 / 16 - p2 + p3)
    assert not np.any(restrict(h[2] + h[3]) - ident / 2)
    # Complement averaging at launch keeps each current, erases all singles.
    flip = n.ID[::-1]
    for op in (n.A, n.B, *j):
        np.testing.assert_array_equal(n.pull(flip, op), op)
    for k in range(1, 7):
        np.testing.assert_array_equal(n.pull(flip, ns.letter(k)), n.ID - ns.letter(k))


def test_independent_release():
    # Use an isolated native turn for preparation, then the free matching.
    path = [(2, 3), (4, 5), (1, 2), (3, 4), (5, 6)]
    for word, expected in ((ns.U, 23 / 32), (ns.V, 15 / 32)):
        labels = dict(enumerate(word, start=1))
        prep = Sector([(3, 4)], {k: labels[k] for k in (3, 4)}, [-1])
        free = Sector(path, labels, [-1] * 5)
        psi = np.zeros(20, dtype=complex)
        for pair, amp in zip(prep.words, prep.evolve(1), strict=True):
            psi[free.words.index(word[:2] + pair + word[4:])] = amp

        def hit(k, site):
            return sum(
                p for w, p in free.distribution(k, psi).items() if w[site - 1] == 4
            )

        rates = [hit(k, 3) for k in (0, 2, 3)]
        held = hit(4, 1)
        np.testing.assert_allclose(
            [ns.infer(*rates)["end_at_four"], held], expected, atol=2e-13, rtol=0
        )
