"""Exact coverage by a pair of time conversions on three finite spectra."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

STEPS = tuple(product((1, 2), repeat=3))


def strips(rates):
    """Each closed strip has two lines (height at 0, height at 1, divisor)."""
    (p, P), (q, Q), (r, R) = rates
    if any(type(x) is not int for interval in rates for x in interval):
        raise ValueError("Use outward-rounded integer bounds on a common scale")
    if not (0 < p <= P and 0 < q <= Q and 0 < r <= R):
        raise ValueError("Unresolved or reversed phase interval")
    return [((b*r, a*q, m*P), (b*R, a*Q, m*p)) for m, a, b in STEPS]


def above(line, floor):
    """Closed portion of [0,1] on which line is at or above floor."""
    left = line[0]*floor[2] - floor[0]*line[2]
    right = line[1]*floor[2] - floor[1]*line[2]
    if min(left, right) >= 0:
        return 0, 1
    if max(left, right) < 0:
        return None
    cross = Fraction(left, left-right)
    return (0, cross) if left >= 0 else (cross, 1)


def on_line(line, bands):
    """Union the eight alternatives so a date gets at most one vote."""
    intervals = []
    for low, high in bands:
        a, b = above(line, low), above(high, line)
        if a is not None and b is not None:
            lo, hi = max(a[0], b[0]), min(a[1], b[1])
            if lo <= hi:
                intervals.append((lo, hi))
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(hi, merged[-1][1])
        else:
            merged.append((lo, hi))
    return merged


def height(line, u):
    return (line[0]*(1-u) + line[1]*u) / line[2]


def maximum(panels):
    """Exact largest number of dates compatible with fixed relative rates."""
    menus = [strips(rates) for rates in panels]
    if not menus:
        raise ValueError("Empty comparison")
    best = 0
    for line in sorted({low for menu in menus for low, _ in menu}):
        events = defaultdict(lambda: [0, 0])
        for menu in menus:
            for lo, hi in on_line(line, menu):
                events[lo][0] += 1
                events[hi][1] += 1
        running = 0
        for u, (enter, leave) in sorted(events.items()):
            running += enter
            if running > best:
                best = running
                split = Fraction(u)
                scale = height(line, split)
                witness = (split/scale, (1-split)/scale)
            running -= leave
    return best, witness


def compatible(rates, left, right):
    """Step triples consistent with zero work at these fixed weights."""
    (p, P), (q, Q), (r, R) = rates
    return [[m, a, b] for m, a, b in STEPS
            if a*q*left + b*r*right <= m*P and m*p <= a*Q*left + b*R*right]

