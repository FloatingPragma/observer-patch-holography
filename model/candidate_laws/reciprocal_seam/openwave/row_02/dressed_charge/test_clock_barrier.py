"""Independent field, parity, suppression and charge checks."""

from fractions import Fraction

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import clock_barrier as b


def test_field_and_launcher():
    # Build the signed currents directly in both orientations. No cut solver.
    for n in (2, 3, 5, 17, 45, 65, 66):
        for shift in ((-1, 0, 1) if n in (5, 17, 45, 65) else (0,)):
            cfg = b.source(n, shift)
            path = cfg["path"]
            for k, commands in enumerate(cfg["commands"]):
                word = cfg["start"].copy()
                f, costs = {}, []
                for i, edge in enumerate(commands):
                    if edge:
                        x, y = edge
                        before = b.arm.Q[word[x]]
                        if i == 0:
                            assert (word[x], word[y]) == (0, 6)
                            word[x], word[y] = (5-k, 4+k)
                        else:
                            word[x], word[y] = word[y], word[x]
                        f[x, y] = f.get((x, y), 0)+b.arm.Q[word[x]]-before
                        f[y, x] = -f[x, y]
                    costs.append(sum(z*z for z in f.values())//2)
                assert sum(costs) == cfg["costs"][k]
                assert costs[-1] == cfg["squares"][k]
                assert [word[i] for i in path] == [5*int(i == k) for i in range(n)]
                assert [f.get(e, 0) for e in zip(path, path[1:])] == [
                    1+int(i < n//2+shift)-3*int(i >= k) for i in range(n-1)]


def parity_det(n, odd, p):
    # Split into reflection sectors. In the even matrix the final hopping
    # is -6 sqrt(2). Work with the characteristic polynomial, no square roots.
    d = n//2
    prev, cur = 1, 6*b.Q-p
    for j in range(1, d+1-int(odd)):
        prev, cur = cur, ((12+j)*b.Q-p)*cur-(1+(j == d))*(6*b.Q)**2*prev
    return cur


def test_gap_and_analytic_upper_bound():
    rows = b.grid()
    assert [r["n"] for r in rows] == list(range(2, 67))
    prev = 36*b.Q
    for r in rows:
        n, gap = r["n"], r["numerator"]
        if not n % 2:
            assert 1000*(gap-1) > 27*36*b.Q
            continue
        assert 0 < gap-1 < gap+1 < prev-1
        prev = gap
        assert 20*(r["shifted"]-1) > 36*b.Q
        assert r["double"] > gap+2
        for k, p in enumerate(b.levels(n)):
            x, y = (parity_det(n, k == 1, t) for t in (p, p+1))
            assert x*y <= 0
        if n >= 7:
            d = n//2
            bound = ratio = Fraction(12, d+10)
            for i in reversed(range(3, d)):
                ratio = 6/(10+i-6*ratio)
                assert ratio < 1
                bound *= ratio
            upper = (12+d)*bound**2/(36*(1-bound**2))
            assert Fraction(gap+1, 36*b.Q) < upper
            if n == 65:
                assert upper < Fraction(3, 10**36)
                assert 2e-38 < r["per_tick"] < 3e-38
        if n >= 17:
            assert r["half_period"] >= 516037
            a, c = b.diagonal(n, -1), b.diagonal(n, 1)
            assert all(i+2 == j for i, j in zip(a, c[::-1], strict=True))
            assert b.levels(n)[2]-b.levels(n)[1] > 36*b.Q//10


def test_counts_with_matrix_exponential():
    banks = b.counts()
    n, t = 17, b.switching_time(17)
    assert t == 516037
    for name, gain, shift in (("normal", 1, 0), ("early", 1, 0), ("double", 2, 0),
                              ("minus", 1, -1), ("plus", 1, 1)):
        d = np.diff(np.eye(n), axis=0)
        i = np.arange(n)
        h = (6*gain*d.T@d+np.diag(np.minimum(i, 2*(8+shift)-i)))/36
        v = np.zeros(n, dtype=complex)
        wait = 0 if name == "early" else 115
        v[0], v[1] = -np.exp(1j*(wait-2)/36), 1
        u = expm(-1j*t*h)
        v = u@v/np.sqrt(2)
        p = np.add.reduceat(abs(np.array([v, u@v]))**2, [0, 8, 9], axis=1)
        bank = np.asarray(banks[name])
        np.testing.assert_array_equal(bank.sum(axis=1), [32768]*2)
        np.testing.assert_allclose(bank/32768, p, atol=.012, rtol=0)
        if name == "normal":
            assert p[0, 2] > .97 and p[1, 0] > .94
        else:
            assert p[0, 2] < .65
        if shift:
            ground = np.linalg.eigh(h)[1][:, 0]
            assert sum(ground[9 if shift < 0 else 0:17 if shift < 0 else 8]**2) > .9996
