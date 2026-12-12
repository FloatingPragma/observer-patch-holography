"""Independent cuts, occupation signs and integer time-series tests for the star."""

from fractions import Fraction as F
from itertools import product
from math import factorial

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import signed_fork as s


def scaled(k, gains):
    """Build 4H from the charge locations and direct permutations."""
    words = s.basis(k)
    m = np.zeros((len(words), len(words)), dtype=int)
    for i, x in enumerate(words):
        m[i, i] = x[1:3].count(s.L)+(k-int(x[3] == s.L))**2
        for leaf, j in enumerate(gains, 1):
            y = list(x)
            y[0], y[leaf] = y[leaf], y[0]
            m[i, i] += int(2*j)
            m[words.index(tuple(y)), i] -= int(2*j)
    return m


def test_loading_and_cuts():
    assert len(s.enrollment()) == 10
    assert s.prepare() == {f"{sign:+d},hub={label}": "1/4"
                           for sign in (-1, 1) for label in (4, 5)}
    sites = sorted(set(sum(s.LINKS, ())))
    d = np.zeros((len(sites), len(s.LINKS)), int)
    for i, (start, end) in enumerate(s.LINKS):
        d[sites.index(start), i], d[sites.index(end), i] = 1, -1
    for k in range(3):
        for word in s.basis(k):
            labels = s.staged(k, 727)
            labels.update(zip(s.SITES, word))
            rhs = np.array([CHARGE_THIRDS[labels[t]] for t in sites])
            flux = np.rint(np.linalg.solve(d[:-1], rhs[:-1])).astype(int)
            np.testing.assert_array_equal(d@flux, rhs)
            np.testing.assert_array_equal(flux, [s.tree(labels)[e] for e in s.LINKS])
            assert flux[3:5]@flux[3:5] == 9*k
            assert flux[5:]@flux[5:] == 28
        for gains in ((1, 1, 1), (.5, .5, .5), (.5, 1, 1)):
            np.testing.assert_array_equal(4*s.generator(k, gains), scaled(k, gains))


def test_permutations_and_gauges():
    assert s.fringe()["minus"] == {"odd": 1, "even": 0}
    assert s.fringe()["phase_numerator"] == 739
    for u in (727, 732):
        paths = [s.route(route, u) for route in s.ROUTES]
        for _, visits, currents, _, _ in paths:
            assert len(visits) == 6 and sum(visits.values()) == 10
            assert all(currents[i, True] == currents[i, False] for i in "ABC")
    # Six distinct occupations, one exchange, returning precisely to HC.
    cycle = [s.PAIRS.index(x) for x in ((0, 3), (1, 3), (0, 1), (1, 2), (0, 2), (2, 3))]
    for sign in (-1, 1):
        links = s.swap_sector(sign)
        for bits in product((-1, 1), repeat=6):
            gauge = np.diag(bits)
            hop = gauge @ links.sum(axis=0) @ gauge
            assert np.prod(hop[cycle[1:]+cycle[:1], cycle]) == sign
        for x in links:
            np.testing.assert_array_equal(x@x, np.eye(6))
    # No hidden motion between even and odd sectors on a spoke.
    u, v = s.embedding(1), s.embedding(-1)
    np.testing.assert_array_equal(u.T@v, 0)
    np.testing.assert_array_equal(u@u.T+v@v.T, 2*np.eye(12))
    assert s.one_stock()["commutator_rank"] == 2


def taylor(gains, sign):
    """At t=4 use integer powers and accumulate the exponential over one factorial."""
    m = scaled(2, gains).astype(object)
    x = s.initial(2, sign).astype(object)
    re, im = x.copy(), 0*x
    n = 100
    for i in range(1, n+1):
        x = m@x
        re = i*re+(1, 0, -1, 0)[i % 4]*x
        im = i*im+(0, -1, 0, 1)[i % 4]*x
    bound = max(abs(m).sum(axis=1))
    tail = F(bound**(n+1), factorial(n+1))/(1-F(bound, n+2))
    assert tail < F(1, 10**20)
    hits = sum(re[i]**2+im[i]**2 for i, x in enumerate(s.basis(2)) if x[1:3] == (s.L, s.L))
    return F(hits, 2*factorial(n)**2)


@pytest.mark.parametrize("gains,even", [((1, 1, 1), .34246840), ((.5, .5, .5), .02758566),
                                         ((.5, 1, 1), .16165602)])
def test_visibility(gains, even):
    result = s.collision(gains, 4)
    for sign, label in ((-1, "odd"), (1, "even")):
        assert float(taylor(gains, sign)) == pytest.approx(result[label], abs=1e-13)
    assert result["even"] == pytest.approx(even, abs=1e-8)
    if gains[0] == gains[1]:
        assert taylor(gains, -1) == 0
    else:
        assert result["odd"] == pytest.approx(.00686541, abs=1e-8)


@pytest.mark.parametrize("gain", [1, .5])
def test_visible_polynomials(gain):
    first = []
    for k in range(3):
        report = s.lines(k, gain)
        matrix = scaled(k, [gain]*3)
        matrix += k*np.eye(len(matrix), dtype=int)
        v = s.initial(k, -1)
        x = v.copy()
        for a in report["coefficients"][1:]:
            x = matrix@x+a*v
        np.testing.assert_array_equal(x, 0)
        lo, hi = map(F, report["first_interval"])
        assert hi-lo < F(1, 10**12)
        first.append((lo+hi)/2)
    assert first[2]-first[1] > first[1]-first[0] > 0
