"""Integer lower-channel contractions and independent pulse and store checks."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt, sqrt

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_emission as e
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_weak_moment_exact import (
    volumes,
)

w = e.w
POLE = 10
EDGE = w.PAIRS.index((1, POLE))


def incident(sign):
    """Integer coefficients in 1, sqrt(2), sqrt(5), sqrt(10) on a single active bin pair."""
    h, c, _ = w.chamber()
    adj, chart, _ = w.ob.marker.geometry()
    turn = next(p for p in chart[::2] if p[POLE] == POLE and adj[0, p[0]])
    r = np.eye(66, dtype=int)[[w.PAIRS.index(tuple(sorted((turn[i], turn[j]))))
                               for i, j in w.PAIRS]]
    g = r+r.T-r@r-r.T@r.T
    a, b = c[:, EDGE], ((10*c-h@c)[:, EDGE])
    return np.array([50*a, sign*5*(g@b), sign*10*(g@a), 5*b], dtype=np.int64)


def inner(a, b):
    out = np.zeros(4, dtype=object)
    for i, j in product(range(4), repeat=2):
        out[i ^ j] += [1, 2, 5, 10][i & j]*(a[i]@b[j])
    return out


def contraction(chart):
    """Trace out the fillers by combinatorics, retaining both charged labels."""
    slow = chart == 0
    p = incident(-1 if slow else 1)
    incident_norm = inner(p.astype(object), p.astype(object))
    frame = w.ob.marker.frame_turns.identity.oriented_cell_frames()[chart]
    v = volumes(frame, 1 if slow else -1)[:, POLE]
    mat = np.zeros((12, 12, 4), dtype=np.int64)
    for pair, row in zip(w.PAIRS, p.T, strict=True):
        mat[pair] = mat[pair[::-1]] = row
    if slow:
        i, j, k, d = np.array([(*word, x) for word in w.WORDS
                                for x in range(12) if x not in word]).T

        def weight(x):
            # For each of 70 assignments holding d, any extra site occurs 35 times.
            return 35*((x == j).astype(int)+(x == k)+(x == d)-(x == i))
    else:
        i, j, k = np.array(w.WORDS).T

        def weight(x):
            return 56*((x == j).astype(int)+(x == k))-70*(x == i)

    amplitude = np.zeros((len(i), 4), dtype=np.int64)
    for x, y in e.m.cur.EDGES:
        perm = np.arange(12)
        perm[x], perm[y] = y, x
        u, l, r = perm[i], perm[j], perm[k]
        current = (2*mat[l, r]-mat[u, l]-mat[u, r])*(weight(x)-weight(y))[:, None]
        a, b = v[:, x, y]
        amplitude += a*current+b*current[:, [2, 3, 0, 1]]*[5, 5, 1, 1]
    result = np.zeros((220 if slow else 12, 4), dtype=np.int64)
    if slow:
        for x, y, coefficient in ((j, k, 2), (i, j, -1), (i, k, -1)):
            triple = e.INDEX[tuple(np.sort([x, y, d], axis=0))]
            np.add.at(result, triple, coefficient*amplitude)
    else:
        for x, coefficient in ((i, 2), (j, -1), (k, -1)):
            np.add.at(result, x, coefficient*amplitude)
    return result.T.astype(object), incident_norm


def bound(coefficients, root):
    """Enclose a polynomial with four radical coefficients per power, by monotonicity."""
    scale = 10**65
    lo = hi = 0
    for degree, row in enumerate(coefficients):
        for factor, c in zip((1, 2, 5, 10), row, strict=True):
            bottom = isqrt(factor*scale**2)
            a = Fraction(bottom, scale)*root[0]**degree*int(c)
            b = Fraction(bottom+1, scale)*root[1]**degree*int(c)
            lo, hi = lo+min(a, b), hi+max(a, b)
    return lo, hi


def check_ratio(numerator, denominator, root, target):
    lower, upper = bound(numerator, root)
    a, b = bound(denominator, root)
    assert a*b > 0
    for value, divisor in product((lower, upper), (a, b)):
        assert abs(value/divisor-Fraction(target)) < Fraction(1, 10**14)


def times_scale(a):
    # sin(72 degrees)^2 / 25 = (5+sqrt(5))/200.
    return 5*a+a[[2, 3, 0, 1]]*[5, 5, 1, 1]


def test_fast_port_strength():
    b, norm = contraction(1)
    adj = w.ob.marker.geometry()[0].astype(int)
    delta = b-b[:, w.ob.chamber()[2]]
    x, y = inner(b, delta), inner(b, delta@adj)
    result = 5*x+y[[2, 3, 0, 1]]*[5, 5, 1, 1]
    check_ratio([times_scale(result)], [norm*(200*240*66*126*45360*20)],
                (1, 1), "0.0000633787012053")


def test_slow_triple_strength():
    b, norm = contraction(0)
    inv = e.move(w.ob.chamber()[2])
    np.testing.assert_array_equal(b[:, inv], -b)
    h = e.triple_sum()
    take = np.flatnonzero(np.arange(220) < inv)
    odd = (h[:, take]-h[:, inv[take]])[take]
    poly = sp.Matrix(odd).charpoly().as_poly()
    pairs = sp.Matrix(w.chamber()[0]).charpoly().as_poly()
    assert pairs.count_roots(sp.Rational(32, 5), sp.Rational(13, 2)) == 0
    interval, = poly.intervals(inf=sp.Rational(32, 5), sup=sp.Rational(13, 2),
                               eps=sp.Rational(1, 10**65))
    (lo, hi), multiplicity = interval
    assert multiplicity == 3 and sp.Rational("6.44881698370") < lo < hi < sp.Rational("6.44881698371")
    root = Fraction(lo), Fraction(hi)
    # At z a simple root of p, p(H)/(H-z) evaluated by polynomial division
    # equals p'(z) times the spectral projector.
    coeff = list(map(int, reversed(poly.sqf_part().all_coeffs())))
    moments = []
    v = b
    for _ in coeff[1:]:
        moments.append(inner(b, v))
        v = v@h
    num, den = [], []
    for i in range(len(moments)):
        total = sum(k*m for k, m in zip(coeff[i+1:], moments))
        num.append(times_scale(total))
        den.append((i+1)*coeff[i+1]*norm*(200*240*66*126*6300))
    check_ratio(num, den, root, "0.0027114551766254")


def test_lifts_and_fifth_turn_selectivity():
    words, columns, _, _, _, targets = e.exits()
    # One unit port contrast and one alternating cube of triples. The Gram
    # depends only on intersection size, so these fix the two constants.
    singles = 2*(words == 1).astype(int)-(words == 2)
    assert np.sum((singles[:, 0]-singles[:, 1])**2) == 2*45360
    cube = np.zeros(len(words), dtype=int)
    for i, j, k in product((0, 1), (2, 3), (4, 5)):
        u, l, d = (np.sum(words[:, [i, j, k]] == label, axis=1) for label in (1, 2, 3))
        cube += (-1)**(i+j+k)*(d == 1)*(2*(l == 2)-((u == 1) & (l == 1)))
    assert cube@cube == 8*6300
    np.testing.assert_allclose(targets.T@targets, np.eye(6), atol=1e-13)
    np.testing.assert_allclose(targets.T@columns, 0, atol=1e-13)
    # The minority-placement sum is zero for each triple at fixed spectator filling.
    totals = np.zeros((220, 126, 6))
    idx = e.INDEX[tuple(np.sort(w.WORDS, axis=1).T)]
    np.add.at(totals, idx, targets.reshape(660, 126, 6))
    np.testing.assert_allclose(totals, 0, atol=1e-13)
    singles = columns.reshape(660, 126, 4)[:, 0]*sqrt(126)
    for pole in range(12):
        bins = w.signs(pole, singles)
        for chart, (active, strength) in enumerate((((2, 3), .0027114551766254),
                                                    ((1, 4), .0000633787012053))):
            a = e.transition(chart, pole)
            np.testing.assert_allclose(a[3:] if chart == 0 else a[:3], 0, atol=1e-13)
            projector = singles.T@bins[list(active)].sum(axis=0)
            np.testing.assert_allclose(a.T@a, strength*projector, atol=1e-14, rtol=0)


def pole_spectrum(size, sign):
    """Keep the fifth-turn fixed vectors of each half-turn parity on position samples."""
    opposite = w.ob.chamber()[2]
    group = [p for p in w.ob.marker.geometry()[1][::2] if p[0] in (0, opposite[0])]
    assert len(group) == 10

    def apply(p, word):
        y = tuple(p[i] for i in word)
        return y if size == 3 else tuple(sorted(y))

    seen, reps, lookup = set(), [], {}
    samples = permutations if size == 3 else combinations
    for x in samples(range(12), size):
        if x in seen:
            continue
        orbit = {(apply(p, x), 1 if p[0] == 0 else sign) for p in group}
        words = {y for y, _ in orbit}
        seen.update(words)
        if len(orbit) == len(words):
            for y, phase in orbit:
                lookup[y] = len(reps), phase
            reps.append(x)
    matrix = 30*np.eye(len(reps), dtype=int)
    for i, j in e.m.cur.EDGES:
        p = np.arange(12)
        p[i], p[j] = j, i
        for row, x in enumerate(reps):
            col, phase = lookup.get(apply(p, x), (0, 0))
            matrix[row, col] -= phase
    return sp.Matrix(matrix).charpoly().as_poly().sqf_part()


def test_no_mixed_lower_line():
    even, odd = (pole_spectrum(3, s)*pole_spectrum(4, s) for s in (1, -1))
    common = even.gcd(odd).sqf_part()
    assert common.count_roots(0, 7) == 0


def test_energy_matched_store_and_controls():
    result = e.run()
    for chart, price in enumerate(result["exits"]):
        a = e.transition(chart, 10)[3*chart:3*chart+3]
        unitary = e.store(a)
        np.testing.assert_allclose(unitary.T@unitary, np.eye(7), atol=1e-13)
        np.testing.assert_allclose(unitary[4:, :4], a, atol=1e-14)
        k = 5-sqrt(10)/2
        for energy in (k-price, k-price+.1):
            total = np.diag([k]*4+[price+energy]*3)
            error = np.linalg.norm(total@unitary-unitary@total)
            assert (error < 1e-13) == (energy == k-price)
    for key, row in result["settings"].items():
        assert sum(row["triple_port_other"]) == row["ready"]
        for n, p in zip(row["triple_port_other"][:2], row["probabilities"], strict=True):
            assert abs(n/row["ready"]-p) < row["radius"]
            if key.endswith("marked"):
                assert n > 0
