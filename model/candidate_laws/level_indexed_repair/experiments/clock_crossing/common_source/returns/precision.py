"""Sharp uniform error on a crossed ring, with free additive waits at both ends."""

from fractions import Fraction
from itertools import product


SETTINGS = tuple(product((False, True), repeat=2))


def opposite(s):
    return not s[0], not s[1]


def alternating(row):
    return sum(row[::2])-sum(row[1::2])


def fit(intervals, response):
    """Fit paid intervals in ring order. Even edge indices precede the odd reader."""
    n = len(response)
    assert n >= 4 and n % 2 == 0
    assert set(intervals) == set(SETTINGS)
    assert all(len(row) == n for row in intervals.values())
    sums = {s: alternating(row) for s, row in intervals.items()}
    contrast = alternating(response)
    slots = {}
    endpoints = {}
    error = {}
    for s in SETTINGS:
        t = opposite(s)
        # One fee table shared by every sender suffices. The two sides
        # of the ring sample complementary pairs of slots.
        slots[s[0], not s[1]] = Fraction(sums[s]-sums[t], 2*n)
        error[s] = Fraction(sums[s]+sums[t]-2*contrast, 2*n)
    for s, observed in intervals.items():
        terms = [0]
        for i, (d, f) in enumerate(zip(observed, response, strict=True)):
            side = (-1)**i
            a, b = s if side > 0 else opposite(s)
            terms.append(d-f-slots[a, not b]-side*error[s]-terms[-1])
        assert terms[-1] == terms[0]
        endpoints[s] = terms[:-1]
    return max(map(abs, error.values())), slots, endpoints


def verify(intervals, response):
    radius, slots, endpoints = fit(intervals, response)
    residuals = []
    for s in SETTINGS:
        waits = endpoints[s]
        for i, (measured, price) in enumerate(zip(intervals[s], response, strict=True)):
            a = s[0] ^ bool(i % 2)
            b = s[1] ^ bool((i+1) % 2)
            predicted = price+waits[i]+waits[(i+1) % len(waits)]+slots[a, b]
            residuals.append(abs(predicted-measured))
    assert max(residuals) == radius
    return radius
