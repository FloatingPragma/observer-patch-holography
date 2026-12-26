"""Audit the local measurements, the finite inverse and the held responses."""

from cmath import exp
from fractions import Fraction
import json
from math import log, pi, sqrt

import sympy as sp

from ...janus import network
from ..test_interval import response
from . import angles, rule, shared


def test_observation():
    # Independently sum the Janus probabilities for all directions and turns.
    kernel = (sp.eye(12)/6 + 5*response(False)/6).expand()
    for a in range(12):
        for j in range(5):
            totals = [0]*11
            for p in range(12):
                end = rule.turn(a, p, j)
                for r in range(12):
                    index = angles.contrast(a, p, r)
                    totals[index] += kernel[a, p]*kernel[end, r]
            assert all(abs(float(sp.expand(q))-angles.likelihood(i, j)) < 1e-13
                       for i, q in enumerate(totals))
    # Two resets from b, then a rotation about a. A rotation about b would forbid this.
    b = 0
    assert (kernel*kernel).expand() == (sp.ones(12)/18 + kernel/3).expand()
    for j in range(4):
        total = sum(kernel[b, a]*kernel[a, p]*kernel[rule.turn(a, p, j), network.opp[p]]
                    for a in range(12) for p in (b, network.opp[b]))
        c = sp.cos(2*sp.pi*j/5)
        assert sp.expand(total-(1-c)/108) == 0


def test_mixture():
    # Check that the signed detector identifies every law on the five final places.
    a = sp.Symbol("a")
    terms = [1, (a-1)/4, -(a+1)/4]
    def probability(i, j):
        if not i:
            return 22
        d = (i-1-j) % 5
        return 5 + (1 if i <= 5 else -1)*(1+4*terms[min(d, 5-d)])
    cols = sp.Matrix([[probability(i, j)*probability(k, j) for j in range(5)]
                      for i in angles.CODES for k in angles.CODES])
    assert cols.subs(a, sp.sqrt(5)).rank() == 5
    steps = sp.Matrix([angles.distribution(j) for j in range(6)])
    assert steps[:5, :].det() == sp.Rational(5, 6)**10
    coeffs = [-3126, 30, -360, 2160, -6480, 7776]
    assert sum(coeffs) == 0 and sum(i*v for i, v in enumerate(coeffs)) != 0
    assert sp.Matrix([coeffs])*steps == sp.zeros(1, 5)
    assert sum(angles.distribution(12)) == Fraction(1)
    # Reduction at a root of 1+5z separates the two conjugate factors.
    z = -pow(5, -1, 521) % 521
    assert sum(z**i for i in range(5)) % 521 == 0
    assert (1+5*z) % 521 == 0 and (1+5*z**4) % 521 == (-24) % 521


def check_moments(hist, n, common):
    root = exp(2j*pi/5)
    def value(c):
        return 0 if not c else (1 if c <= 5 else -1)*angles.SCALE*root**((c-1) % 5)
    low = ((1+5*root)/6)**n
    high = ((1+5*root**2)/6)**n
    count = sum(hist)
    for k, expected in enumerate((low, high if common else low*low,
                                  1 if common else abs(low)**2)):
        measured = 0j
        for i, freq in enumerate(hist):
            a, b = value(i//11), value(i % 11)
            measured += freq*(a, a*b, a*b.conjugate())[k]
        error = measured/count - expected
        radius = angles.SCALE**(1 if k == 0 else 2)*sqrt(2*log(2880)/count)
        assert max(abs(error.real), abs(error.imag)) < radius


def test_shared():
    record = shared.collect()
    assert record == json.loads(shared.RECORD.read_text(encoding="utf-8"))
    assert record["count"] == 528
    assert record["returns"] == [[10, 1]]*8
    for m, (_, close, earlier) in enumerate(record["shortcut"]):
        assert not close and (earlier > 0) == (m > 0)
    data = record["matching"]
    assert [a[0] for a in data["ages"]] == list(range(1, 12))
    assert data["excluded"][:6] == [0]*6 and sum(data["excluded"][6:]) > 0
    for i, (decision, _) in enumerate(data["assignments"]):
        assert decision == -1 or decision == min(i, 6)
    for n in shared.AGES:
        for common in (False, True):
            hist = data["shared" if common else "local"][str(n)]
            assert sum(hist) == 40*6*(60 if common else 16)
            check_moments(hist, n, common)
    free = record["free"]
    for m, hist in enumerate(free["groups"]):
        assert sum(hist) > 0
        assert all(not freq or any(angles.likelihood(c, j) for j in range(m+1))
                   for c, freq in enumerate(hist))
    assert all(not freq or angles.table(1, True)[i]
               for i, freq in enumerate(free["isolated"]))


def test_order():
    for mode in ("local", "shared"):
        books = rule.settle(0, 14888027, mode=mode, order=0)
        assert all(books == rule.settle(0, 14888027, mode=mode, order=i) for i in (1, 2))
