"""Audit the ordinary two-stock frequencies and return channel."""
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_balance as ob


def test_exact_two_frequencies_and_characters():
    h2, p, opposite = ob.chamber()
    adj, chart, _ = ob.marker.geometry()
    assert np.array_equal(opposite[opposite], np.arange(12))
    assert np.all((adj@adj)[np.arange(12), opposite] == 0)
    assert np.array_equal(p, p.T) and np.array_equal(p@p, 60*p)
    assert np.trace(p) == 8*60
    assert np.array_equal(h2@p, p@h2)
    d = h2-10*ob.UNIT
    dp = d@p
    assert np.array_equal(d@dp, 2*p)
    for k in chart[::2]:
        # Each of (p ± dp/sqrt(2))/120 has exactly this character.
        positions = ob.lift(k)
        assert np.trace(p[positions]) == 120*ob.character(k)
        assert np.trace(dp[positions]) == 0
    for x in range(12):
        u = ob.reference(x)
        assert round(np.linalg.det(u.T@u)) == 80
        assert np.array_equal(adj@u, -u)
        j = ob.insert(x, u)
        for q in (p, dp):
            assert np.array_equal(j.T@q@j, 5*(u.T@u))
        # A neutral wave uniform on the other eleven ports is invisible.
        uniform = np.ones(12, dtype=int)
        uniform[x] = 0
        assert not np.any(p@ob.insert(x, uniform))
    with pytest.raises(ValueError):
        ob.insert(0, np.ones(12))


def test_ordered_pair_against_full_words():
    # Build every image by acting on the two letters and ten vacancies.
    edges = ob.marker.frame_turns.CELL_SEAMS
    h2, _, _ = ob.chamber()
    for stocks in ((5, 4), (6, 4)):
        independent = np.zeros_like(h2)
        for i, (x, y) in enumerate(ob.WORDS):
            word = [0]*12
            word[x], word[y] = stocks
            for a, b in edges:
                w = word.copy()
                w[a], w[b] = w[b], w[a]
                j = ob.WORDS.index((w.index(stocks[0]), w.index(stocks[1])))
                independent[i, i] += 1
                independent[i, j] -= 1
        assert np.array_equal(independent, h2)
    np.testing.assert_array_equal(ob.return_map(10, 8), np.arange(len(ob.WORDS)))


def test_fifth_turn_factorization_and_fast_control():
    h2, p, _ = ob.chamber()
    ev, v = np.linalg.eigh(h2/2)
    for sign in (-1, 1):
        col = v[:, np.isclose(ev, 5+sign/sqrt(2))]
        assert col.shape == (132, 4)
        np.testing.assert_allclose(p@col, 60*col, atol=1e-12)
        for axis in range(12):
            slow = 2*col.T@ob.readout(axis, [1, 3], col)-np.eye(4)
            fast = 2*col.T@ob.readout(axis, [1, 2], col)-np.eye(4)
            r = col[ob.axes()[axis]].T@col
            a = ob.expm(-1j*np.pi*slow/5)
            b = ob.expm(3j*np.pi*fast/5)
            np.testing.assert_allclose(a@b, r, atol=1e-12)
            for rotation in (a, b):
                np.testing.assert_allclose(np.linalg.matrix_power(rotation, 5), -np.eye(4), atol=1e-12)


def test_clock_withheld_wait_and_two_signs():
    data = ob.run()
    assert len(data) == 5
    adj, _, _ = ob.marker.geometry()
    _, _, opposite = ob.chamber()
    for r in data.values():
        x = r["port"]
        assert 0 < r["selected"] < r["upper"] < r["trials"]
        for name, gain in (("ordinary", 1.), ("half", .5)):
            reading = r[name]
            for (lo, hi), s in zip(reading["energies"], (-1, 1), strict=True):
                assert lo < gain*(2+s/sqrt(2)) < hi
                assert hi-lo < (.002 if gain == 1 else .01)
            assert reading["zero_error"] < 2*sqrt(24)*ob.RADIUS
            assert reading["third_error"] < reading["third_bound"] < .001
        for sign, label in ((1, "slow"), (-1, "fast")):
            table = np.where(adj[x], 1, -1)*sign/sqrt(5)
            table[x], table[opposite[x]] = 1, -1
            np.testing.assert_allclose(np.array(r[label])/ob.SHOTS, (1+table)/2,
                                       atol=ob.RADIUS, rtol=0)
    for sign, row in zip((-1, 1), data[ob.ladder.source.route.LEAD]["return"], strict=True):
        assert abs(row["keep"]-(1+sign/sqrt(2))/24) < 1e-12
        for label in ("slow", "fast"):
            expected = 2/3+sign*sqrt(2)/24
            assert abs(row[label]["best_lower"]-expected) < 1e-12
            rates = np.array(row[label]["banks"])/ob.SHOTS
            np.testing.assert_allclose(rates[:, 0], 1, atol=ob.RADIUS, rtol=0)
            np.testing.assert_allclose(rates[:, 1], .5, atol=ob.RADIUS, rtol=0)
    with pytest.raises(ValueError, match="splitting"):
        ob.decode([1]*6, 1e-6, .25)


def test_clock_recovers_distinct_prices_without_gain():
    ts = np.array([0, .25, .5, 1, 2, 3])
    for low, high, p in ((-2.6, 1., .3), (4.1, 6.9, .8), (-.2, 2.8, .91)):
        signal = p*np.exp(1j*ts*(low+.25))+(1-p)*np.exp(1j*ts*(high+.25))
        for (a, b), e in zip(ob.decode(signal, 1e-8, .25), (low, high), strict=True):
            assert a < e < b and b-a < 1e-5
    with pytest.raises(ValueError, match="Short clock"):
        ob.decode(np.cos(4*ts)*np.exp(1j*ts*1.25), 1e-8, .25)
