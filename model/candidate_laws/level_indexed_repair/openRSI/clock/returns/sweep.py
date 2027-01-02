"""Exact controls for timing and frequency comparisons on a supported link."""

from fractions import Fraction as Q
from math import prod


def log_bounds(r):
    """Geometric remainder on the odd series for log(r), r >= 1."""
    z = (r-1)/(r+1)
    assert Q(0) <= z < 1
    n = 10
    y = sum(2*z**i/i for i in range(1, 2*n, 2))
    return y, y + 2*z**(2*n+1)/((2*n+1)*(1-z*z))


def area(samples, b):
    """Times and exact first-light frequency ratios in sender order."""
    a = b/4
    low = high = Q(0)
    for (x, r), (y, s) in zip(samples, samples[1:]):
        h = y-x
        assert h > 0 and min(r, s) >= 1 and b > 0
        g, k = 1-1/r, 1-1/s
        change = k-g
        assert -a*h <= change <= b*h
        err = (change+a*h)*(b*h-change)/(2*(a+b))
        assert 0 <= err <= 5*b*h*h/32
        mid = h*(g+k)/2
        low += max(0, mid-err)
        high += min(h, mid+err)
    return low, high


def check():
    # F = 1 + max(u,0), S(0) = 0. Direct increment 1/2.
    step, slope = Q(1, 2), Q(1)
    # Chart emissions at u = -1/2, 0, 1/2, 1. Tail exp(S) = 1, 3/2, 2.
    def profile(u):
        return 1+max(Q(0), u)

    launches = [-step, Q(0), step, 2*step]
    ratios = [profile(u+step)/profile(u) for u in launches]
    _, first, second, held = ratios
    assert (first-1)/(second-1) == Q(3, 2)
    assert 1+(first-1)/2 == held == Q(5, 4)
    # Trip costs step and log(first) in the two windows. A change in
    # wait corrupts a registration-only estimate.
    tail_low, tail_high = log_bounds(first)
    assert tail_high-tail_low < Q(1, 10**14)
    last = 1
    for count in (1, 2, 4, 8, 16, 32):
        grid = [step*Q(i-count, count) for i in range(count+1)]
        samples = [(u, profile(u+step)/profile(u)) for u in grid]
        l, h = area(samples, slope)
        lo, hi = l+tail_low, h+tail_high
        assert lo <= step <= hi and hi-lo < last
        assert hi-lo <= Q(5, 64*count) + tail_high-tail_low
        last = hi-lo
        if count == 8:
            assert lo > Q(49, 100) and hi < Q(51, 100)
            for delay in (Q(0), Q(1, 7), -Q(1, 8)):
                est = step-(tail_high+delay)+tail_low, step-(tail_low+delay)+tail_high
                assert (lo <= est[0] <= est[1] <= hi) == (delay == 0)
                if delay:
                    assert est[1] < lo or est[0] > hi
    # Growth to S=log(2). Same final slope, delayed onset at log(4/3).
    assert prod(ratios[:3]) == 2
    assert Q(2)/Q(4, 3) == Q(3, 2) != prod(ratios[:3])
    print("Eight gaps within 0.01 of 1/2. Held ratio 5/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
