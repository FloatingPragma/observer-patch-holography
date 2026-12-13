"""Implement the sign arm by paid nearest contacts and compare with its closed form."""

from ..work.rule import exchange
from .flight import Word, partner, replace, step, OFFSET

TERMINAL = 144


def booked(w, slots, a, b):
    """Exchange occupied weak labels. Their credit stays at its holder."""
    k, s = slots[a, b]
    u, c = w.at[-2:]
    assert {u, c} == {a, b} and w.centre[k] % 2 == 1
    f = w.electric[k] - OFFSET
    left = 4 if ((u == a) == (s == 1)) else 5
    out = exchange(left, 9 - left, f, TERMINAL - f * f)
    assert out.admitted
    value = int(out.term.flux)
    assert value**2 + out.reserve == TERMINAL
    return Word(
        w.at[:3] + (c, u), w.coin, replace(w.electric, k, OFFSET + value), w.centre
    )


def analyzer(w, data):
    """Choose the same route for both internal alternatives, from load reports."""
    _, edges, slots, paths, *_ = data
    a, b = sorted(w.at[-2:])
    route = paths[a, b]
    if len(route) == 1:
        out = booked(w, slots, a, b)
    else:
        k, s = route[0]
        i, j = edges[k]
        mid = j if s == 1 else i
        assert a in (i, j) and mid not in w.at and w.coin == -1
        moved = step(w, i, j, k, TERMINAL)
        assert moved.coin == mid
        swapped = booked(moved, slots, mid, b)
        out = step(swapped, i, j, k, TERMINAL)
        assert out.coin == -1 and mid not in out.at
    assert out == partner(w, paths)
    return out
