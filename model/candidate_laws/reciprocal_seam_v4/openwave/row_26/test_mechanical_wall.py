"""Natural schedules, signed comparisons and exact finite wall responses."""

from itertools import combinations, pairwise
import json

import numpy as np

from ...dynamics import Sector
from . import mechanical_wall as m, one_visit, six_radii as s

DATA = json.loads(m.OUT.read_bytes())


def test_receipt_and_native_turns():
    assert m.read() == DATA
    c = DATA["chart"]
    for skip, second in [(0, m.B), (1, m.HELD)]:
        owners = c["holders"][skip:]
        order = np.argsort(c["priorities"][skip:]) + skip
        edges = list(pairwise(c["holders"]))
        sector = Sector(
            [edges[k] for k in order],
            {x: 1 + (x == owners[0]) for x in owners},
            [c["field"][k] for k in order],
        )
        assert [set(order[list(t)]) for t in sector.layers] == [set(m.A), set(second)]
        idx = [s.PATH.index(sector.owners[w.index(2)]) for w in sector.words]
        matrix = np.column_stack([sector.evolve(2, x) for x in np.eye(len(idx))])
        expected = s.EYE
        for j in m.A + second:
            expected = s.T[j] @ expected
        phase = np.exp(-2j * (31 - skip) / 108)
        np.testing.assert_allclose(
            matrix, phase * expected[np.ix_(idx, idx)], atol=1e-13, rtol=0
        )


def test_signed_counts():
    # Common-basis equality is (I + Swap)/4 for any two colours read.
    a = np.zeros((9, 9), complex)
    for basis in one_visit.bases():
        for v in basis.T:
            ray = np.kron(v, v)
            a += np.outer(ray, ray.conj())
    np.testing.assert_allclose(
        a,
        np.eye(9) + np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()],
        atol=2e-15,
        rtol=0,
    )
    for signs, coeff in [
        (m.SIGNS, [6, -6, 3]),
        (m.SIGNS[[1, 0, 2, 3, 4, 5]], [2, 2, -1]),
    ]:
        terms = np.zeros(3, int)
        for i, j in combinations(range(6), 2):
            k = abs(s.RING.index(i) - s.RING.index(j))
            terms[min(k, 6 - k) - 1] -= signs[i] * signs[j]
        assert terms.tolist() == coeff
    for name, trial in DATA["trials"].items():
        assert (trial["inferred_pressure"] == trial["live_odds"][0]) == (
            name != "unmoved_marker_at_288"
        )


def test_equal_pairs_opposite_score_changes():
    # Unnormalized columns of total squared norm 36. Every computation to
    # the score is dyadic and below the exact binary64 integer limit.
    even = np.zeros((729, 3), complex)
    for j in range(3):
        even[[3**j, 3 ** (5 - j)], j] = 1
    even = np.tile(even, (1, 6))
    uniform = np.zeros((729, 24), complex)
    uniform[0] = 1
    other = np.column_stack((one_visit.three(), uniform))

    def odd(x, j):
        d = x - x[s.SWAP[j]]
        return np.vdot(d, d).real / 4

    def score(x):
        value = 2 * (odd(x, 0) + odd(x, 4))
        for j, k in [(1, 0), (1, 2), (3, 2), (3, 4)]:
            value += odd(x, j) + 2 * odd(m.turn(x, [j]), k)
        return value

    for z, num, change in [(even, 2, 4), (other, 5, -5)]:
        assert np.vdot(z, z) == 36
        for order in (m.A, m.B):
            v = m.turn(z, order)
            np.testing.assert_array_equal(v @ v.conj().T, z @ z.conj().T)
        g = m.turn(z, m.A + m.HELD)
        for x in (z, g):
            for i, j in combinations(range(6), 2):
                d = x - x[s.GRID.swapaxes(i, j).ravel()]
                target = 0 if i + j == 5 else 24
                if x is g and i < 2 and j > 3:
                    target = 12
                assert np.vdot(d, d) == target
            assert score(x) == 84
        assert 48 * odd(m.turn(g, m.A), 2) == 36 * num
        assert 32 * (score(m.turn(g, m.A + m.HELD)) - 84) == 36 * change
