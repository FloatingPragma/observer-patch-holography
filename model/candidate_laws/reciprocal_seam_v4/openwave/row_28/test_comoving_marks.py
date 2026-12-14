"""Check the clock intervals and both optical controls independently."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
import json
from math import cos, exp, pi

from . import comoving_marks as m


def test_conformal_span():
    receipt = json.loads(m.OUT.read_bytes())
    assert m.run() == receipt
    _, _, starts = m.gaps()
    # Alternating sides and diagonals, including a complete span on one clock.
    for n, stride in ((30, 3), (30, 5), (24, 6)):
        assert n % (2 * stride) == 0
        assert set(range(0, n, stride)) <= set(starts)
    eps = F(1, 20)
    assert 2 * (3 * (1 + eps)) ** 2 < ((1 - F(1, 24)) * 5 * (1 - eps)) ** 2
    assert 4 * (1 - eps) == F(19, 5) > pi
    assert receipt["measured_expansion"] is receipt["horizon_area"] is None


def test_rate_bracket():
    _, _, starts = m.gaps()
    assert {0, 5, 21, 27} <= set(starts)
    with localcontext() as ctx:
        ctx.prec = 60
        for numerator in (8293, 8294):
            h = F(numerator, 10**6)
            lo, hi = m.margin(h)
            rate = Decimal(numerator) / 10**6
            early = 1 - (-10 * rate).exp()
            late = (-21 * rate).exp() - (-33 * rate).exp()
            assert lo < F(early - late) < hi
            assert (early < late) == (numerator == 8293)


def test_controls_by_integration():
    _, _, starts = m.gaps()
    for h in (0, 0.001):

        def span(n, d):
            if not h:
                return d / 1.8
            return (exp(-h * n) - exp(-h * (n + d))) / (1.8 * h)

        for n in starts:
            for k, dot in ((3, 0.05**2), (6, 2 * 0.05**2 - 1)):
                assert 0 < span(n, k - 1) < pi
                # A bin may end beyond pi. Only compare the first arc.
                assert cos(span(n, k - 1)) > dot
                assert span(n, k) >= pi or cos(span(n, k)) < dot
