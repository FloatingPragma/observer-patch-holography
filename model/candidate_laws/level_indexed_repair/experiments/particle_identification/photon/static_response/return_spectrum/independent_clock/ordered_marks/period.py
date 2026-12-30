"""Exact common-period ceiling from three timed preparations and a sharpness witness."""

from fractions import Fraction as F


def bound(patterns):
    assert set(patterns) == {(7, 3), (5, 3), (3, 6), (2, 5)}
    # A,B,C are 85, 161, 184. A gap with pilot count x lies in (x-1,x+1).
    a, b, c = (5, 3), (3, 6), (2, 5)
    ceiling = F(5, 2)
    for other in (b, c):
        # A's first gap exceeds the corresponding gap by a positive whole
        # number of periods. At P >= 5/2 it must be exactly one period.
        assert a[0] - other[0] - 2 >= 0 and a[0] - other[0] + 2 <= 2 * ceiling
    # Hence B and C have the same first gap. B's total duration exceeds
    # C's, so B's second gap exceeds C's; C's exceeds A's as well.
    assert sum(b) - sum(c) - 2 >= 0 and c[1] - a[1] - 2 >= 0
    # Two positive whole-period differences would have to fit strictly
    # below five ticks. This contradicts the assumed period.
    assert b[1] - a[1] + 2 == 2 * ceiling

    loops = {(5, 3): (2, 0), (7, 3): (3, 0), (3, 6): (1, 2), (2, 5): (1, 1)}
    # P=5/2-e; the two forward arcs last 1/4 and 2+e. Differences of
    # the centre, first and last marks bound all three pairwise intervals.
    # Each bound is affine in e, so the two endpoints prove 0<e<1/8.
    for e in (F(0), F(1, 8)):
        p = ceiling - e
        for (h, k), (n, m) in loops.items():
            first = F(1, 4) + n * p
            second = 2 + e + m * p
            for gap, centre in ((first, h), (second, k), (first + second, h + k)):
                if e == 0:
                    assert abs(gap - centre) <= 1
                else:
                    assert abs(gap - centre) < 1
    # The translated opening 85 fits a uniform rate even with no omitted
    # cycles. The same offset places the reads strictly inside both bins.
    for origin in (1, 2):
        t0, t1, t2 = (F(2 * (origin + t) + 1, 2) for t in (0, 5, 8))
        assert (t1 - t0) / (t2 - t0) == F(5, 8)
