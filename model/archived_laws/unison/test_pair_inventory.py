"""Audit the two equilibrium tests without using simulated event times."""
from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
import pytest

from . import pair_inventory as pi


def test_census_by_enumeration():
    for q in (-2, -1, 0, 1, 2):
        m = (8-abs(q))//2
        books = [v for v in product(range(3), repeat=8) if sum(v) == 8+q]
        for ratio in [1, 7, 25]:
            w = [0]*(m+1)
            for x in books:
                j = min(x.count(0), x.count(2))
                w[j] += ratio**(m-j)
            for k in range(1, m+1):
                assert pi.populations(pi.Counts(8, q, k, 1), ratio) == (w[0], sum(w[1:]), sum(w[k:]))


def test_uniform_split_bound_on_a_correlated_process():
    # A stationary cyclic permutation with a random starting place.
    # All visits are dependent. Coefficients include both log-linear and
    # strictly log-concave sequences. The test only sees active starts.
    for a in [[1,1,1,1], [27,9,3,1], [2,8,7,3]]:
        weights = [comb(6, j)*comb(6-j, j)*u for j, u in enumerate(a)]
        cycle = [j for j, w in enumerate(weights) for _ in range(w)]
        p = []
        for i, k in enumerate(cycle):
            if k:
                _, num, den = pi.split(pi.Counts(6, 0, k, len(cycle)-i))
                p.append(Fraction(num, den))
        for i, x in enumerate(sorted(p), 1):
            assert x >= Fraction(i, len(p))


def test_split_dominates_either_tail():
    for n, q in [(32, 0), (40, 4), (47, -3)]:
        m = (n-abs(q))//2
        for k, t in product(range(1, m+1), [1, 13, 30]):
            r, num, den = pi.split(pi.Counts(n, q, k, t))
            for a in (1, r, r*3):
                w = [comb(n, j)*comb(n-j, j+abs(q))*a**(m-j)*2**(m*m-j*j)
                     for j in range(m+1)]
                true = min(sum(w[1:]), 2*min(w[0]*t, sum(w[k:])))
                assert num*sum(w[1:]) >= den*true


def test_hold_score_against_kernels():
    contacts = np.array([[2,1,100],[0,1,10],[3,0,45],[0,0,200]])
    for r in [1, 2, 5, 25, 100, 1000]:
        same, tilted = pi.contact_bound(contacts, r)
        for v in [0., -1., 1., 4.]:
            # A stationary heat bath mixed with retention. Both input
            # orientations can also remain unchanged.
            z = r+np.exp(v)+np.exp(-v)
            for refresh in (.01, .5, 1.):
                loss = refresh*r/z
                keep = 1-refresh+loss
                log = -7*np.log(loss)-355*np.log(keep)
                assert tilted <= 1.e6*log
                if v == 0:
                    assert same <= 1.e6*log
        assert tilted <= same
    assert pi.contact_bound(np.array([[1,0,100]]), 25)[1] == 0
    assert pi.contact_bound(np.array([[1,1,100]]), 25) == (4400000,4400000)


def test_tiny_bounds_and_failures():
    assert pi.upper(1, 10**730) == '1.000e-730'
    assert pi.upper(99999, 1000000) == '1.000e-1'
    assert pi.upper(1, 6) == '1.667e-1'
    with pytest.raises(ValueError):
        pi.populations(pi.Counts(6, 2, 3, 10), 25)
    with pytest.raises(ValueError):
        pi.contact_bound(np.ones((1,3), int), 0)
