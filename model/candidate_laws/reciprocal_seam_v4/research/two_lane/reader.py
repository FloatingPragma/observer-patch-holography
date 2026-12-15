"""Infer prices and make return predictions from receiver counts only."""

from math import acos, asin, atan2, cos, hypot, pi, sin, sqrt

from . import counts


def plus(*ranges):
    return [sum(x) for x in zip(*ranges, strict=True)]


def times(x, y):
    p = [a*b for a in x for b in y]
    return [min(p), max(p)]


def change(stops, label, size):
    before, after = stops
    p, q = before[label], after[label]
    if len(p) != 3 or len(q) != 3:
        raise ValueError("Incomplete matching")
    terms = [counts.difference(counts.bounds(j), counts.bounds(i))
             for i, j in zip(p, q, strict=True)]
    return [2*size*x for x in plus(*terms)]


def bill(scale, hits, depth, stops):
    if depth not in (0, 1):
        raise ValueError("Unregistered field")
    guide = times(scale["gain"], change(stops, "guide", 32))
    store = times(scale["gain"], change(stops, "store", 3))
    before, after = [counts.bounds(s["tail"]) for s in stops]
    tail = times(scale["unit"], [depth*9*64*x for x in counts.difference(after, before)])
    accepted = counts.bounds(hits)
    return dict(guide=guide, store=store, field=tail, accepted=accepted,
                price=counts.ratio(plus(guide, store, tail), accepted))


def point(record, case):
    """Cosine and signed lag. Vacancy outputs reverse the order of the first pair."""
    (a, b), (c, d) = record
    x = counts.frequency(a)-counts.frequency(b)
    return (-x if case == "remove" else x), counts.frequency(c)-counts.frequency(d)


def clock(record, case):
    x, y = point(record, case)
    radius = 2*sqrt(2)*counts.ERROR
    if y <= radius:
        raise ValueError("Unresolved stationary lag")
    centre = atan2(y, x)
    width = asin(radius/hypot(x, y))
    return [centre-width, centre+width]


def moving(record, case):
    x, y = point(record, case)
    width = 2*counts.ERROR
    if abs(x)+width >= 1 or (case == "neutral" and abs(y) > width):
        raise ValueError("Unresolved moving clock")
    return [acos(x+width), acos(x-width)]


def gap(charged, neutral, case):
    p, q = moving(charged, case), moving(neutral, "neutral")
    a, b = counts.difference(times(p, p), times(q, q))
    if a <= 0:
        raise ValueError("Unresolved squared difference")
    return [sqrt(a), sqrt(b)]


def midpoint(x):
    return sum(x)/2


def half(x):
    return (x[1]-x[0])/2


def forecast(price, gain, k, t):
    """Propagate operator uncertainty before converting it to two estimates."""
    if price[0] <= 0 or gain[0] <= 0:
        raise ValueError("Unresolved price or gain")
    chord = 2*sin(pi*k/16)
    m = midpoint(price)
    e = hypot(m, chord*midpoint(gain))
    radius = t*hypot(half(price), chord*half(gain))+2*counts.ERROR
    return [cos(t*e), m/e*sin(t*e), radius]
