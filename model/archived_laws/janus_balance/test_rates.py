"""Reconstruct the table from integer choices before comparing with the proposed log."""

from functools import cache
from itertools import product
from math import sqrt

import numpy as np
import pytest

from ..janus import law as janus
from . import four, rates
from .exact import Q, ROOT
from .test_five import H, I, X, Y, Z, rank, reference, tensor


@cache
def weight_table():
    w = rates.exact_weights()
    return [(k, flag, mass) for k, prob in enumerate(w)
            for flag, mass in ([(0, prob)] if k < 2 else [(3, prob)] if k == 6 else
                               [(1, prob/2), (2, prob/2)])]


def test_counts_from_native_pole():
    aligned = sum((Q(a, b)/40 for p in (0, janus.network.opp[0])
                   for a, b in [janus.weight(0, p)]), Q())
    assert aligned == (ROOT-1)/4
    assert rates.COUNT == 94
    p, q, m, n, z, spare, last = rates.exact_weights()
    assert p+q+m+n+z+spare+last == 1
    assert p+q == (30-13*ROOT)/2
    assert p-q == ROOT*(p+q)/5
    assert (m+n+z+spare)/2 == (-81+37*ROOT)/8
    assert m == ROOT*n
    assert last == (25-11*ROOT)/4
    assert all(v > 0 for v in rates.exact_weights())


def test_no_smaller_one_test_lottery():
    # A and B are counts for the complete, seven-way lottery. Conversion
    # to the basis (1, ALIGN) fixes every per-row integer pair uniquely.
    p = (ROOT-1)/4
    for total in range(1, rates.COUNT):
        for b in range(total+1):
            norm = total-b+b*p
            for prob in rates.exact_weights():
                v = norm*prob
                x, y = v.a+v.b, 4*v.b
                if x < 0 or y < 0 or x.denominator != 1 or y.denominator != 1:
                    break
            else:
                pytest.fail(f"Smaller ticket count {total}")


@cache
def mean(p, q):
    v = [np.array([float(w) for w in four.coordinates(port)]) for port in (p, q)]
    a, b, c = (v[0]+v[1])/2
    return (I+a*X+b*Y+c*Z)/2


def prepared(signs):
    l, m, n, r = signs
    rho = np.zeros((32, 32), dtype=complex)
    for u, j, k, v in product(rates.SIGNS, repeat=4):
        for mode, pair, w in weight_table():
            left = mean(*(rates.axial(0, u, bit) for bit in rates.SIGNS))
            near = mean(*(rates.side(pair//2, l*u, j, bit) for bit in rates.SIGNS))
            centre = mean(*(rates.middle(mode, pair, m*j, k, bit) for bit in rates.SIGNS))
            far = mean(*(rates.side(pair % 2, r*v, n*k, bit) for bit in rates.SIGNS))
            right = mean(*(rates.axial(0, v, bit) for bit in rates.SIGNS))
            rho += float(w.a+w.b*sqrt(5))/16*tensor(left, near, centre, far, right)
    return rho


def test_selector_and_retry():
    class Source:
        def __init__(self, value, pole):
            self.choices = iter((value, rates.COUNT-1-6))
            self.words = iter((pole,))

        def randrange(self, size):
            assert size == 94
            return next(self.choices)

        def getrandbits(self, bits):
            assert bits == 64
            return next(self.words)

    # Prefix 0 selects pole 0. The quarter point is in an off-axis interval.
    # After rejection the next ticket is plain in group 6.
    count = 0
    for k, (a, b) in enumerate(rates.TICKETS):
        for i in range(a+b):
            assert rates.selector(Source(count, 0)) == k
            retry = Source(count, 1 << 62)
            assert rates.selector(retry) == (k if i < a else 6)
            assert bool(list(retry.choices)) == (i < a)
            count += 1
        assert sorted(rates.flags(k, s) for s in rates.SIGNS) == (
            [0, 0] if k < 2 else [3, 3] if k == 6 else [1, 2])
    assert count == rates.COUNT


def test_native_integer_obstruction():
    # A single signing suffices when it rules out every common square-free part.
    from .support import edges

    for level in (0, 1):
        links = edges(level)
        n = len(links)*2//3
        skew = np.zeros((n, n), dtype=np.int64)
        for i, j in links:
            skew[i, j], skew[j, i] = 1, -1
        square = -skew @ skew
        assert np.trace(square) == 3*n
        assert np.trace(square @ square) == 15*n
        for d in (1, 2, 3, 5, 6, 7):
            residual = square.copy()
            for k in range(1, 4):
                if d*k*k <= 9:
                    residual = residual @ square - d*k*k*residual
            assert np.any(residual)


def test_weight_identities():
    g = ROOT/5
    s, r = (1+g)/2, ROOT-2
    a, e = (r+g/2)/2, (r-g/2)/2
    u, v, major, minor, third, _, other = rates.exact_weights()
    p, q = u+v, (1-u-v-other)/2
    assert u == p*s
    assert s*(1-p-q) == a
    assert major == ROOT*minor
    assert s*(p*g/2 + minor/2) == g/4
    assert s*s*other == r*g/2
    assert s*s*minor/2 == r*g/4
    assert s*s*(ROOT-1)*third/4 == e


@pytest.mark.parametrize("signs", product(rates.SIGNS, repeat=4))
def test_exact_profile(signs):
    l, m, n, r = signs
    p, s = tensor(X, X, I, I, I), tensor(I, I, I, X, X)
    q = tensor(I, Y, (sqrt(5)*X+Y)/sqrt(6), I, I)
    z = tensor(I, I, (-X+sqrt(5)*Y)/sqrt(6), Y, I)
    h = H*((l*p+r*s)/2 + sqrt(6)*(m*q+n*z)/4)
    rho = prepared(signs)
    np.testing.assert_allclose(rho, reference([h]), atol=2e-13, rtol=0)
    assert [rank(rho, k, 5-k) for k in range(1, 5)] == [2, 4, 4, 2]
    # Check the whole transported endpoint question at five nominal steps.
    w, basis = np.linalg.eigh(h)
    u = (basis*np.exp(-1j*np.pi*w/H)) @ basis.conj().T
    start = tensor(Z, I, I, I, I)
    target = start
    for link in (l*p, m*q, n*z, r*s):
        target = -1j*link@target
    np.testing.assert_allclose(u@start@u.conj().T, target, atol=2e-13, rtol=0)
