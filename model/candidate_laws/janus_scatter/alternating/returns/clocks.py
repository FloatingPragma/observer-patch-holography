"""Two local phase readings. The interval reader has no book or event addresses."""

from dataclasses import dataclass
from math import lcm

from ..echo.chart import slots


class BrokenClock(ValueError):
    """An observed gap or disagreement inside one reference window."""


@dataclass(frozen=True)
class Stamp:
    turn: tuple
    ring: tuple
    spare: tuple


def rotate(tags, steps):
    """Advance the phase of a full circuit, changing signs on transfer."""
    return tuple((-1 if steps % 2 else 1)*tags[(j-steps) % len(tags)]
                 for j in range(len(tags)))


def quarter(pair, steps):
    a, b = pair
    for _ in range(steps % 4):
        a, b = b, -a
    return a, b


def period(tags):
    return next(d for d in range(1, 2*len(tags)+1) if rotate(tags, d) == tags)


def unique_for_range(stamp, maximum, spare=False):
    cycle = lcm(4, period(stamp.ring), period(stamp.spare) if spare else 1)
    return cycle > maximum


def intervals(a, b, maximum):
    """Every compatible delay. No restriction to a particular return cycle."""
    hand, ring, spare = set(), set(), set()
    for d in range(maximum+1):
        if quarter(a.turn, d) == b.turn:
            hand.add(d)
        if rotate(a.ring, d) == b.ring:
            ring.add(d)
        if rotate(a.spare, d) == b.spare:
            spare.add(d)
    return hand, ring, hand & ring, hand & ring & spare


def ring_phase(near, h, k, book, r, size, forward):
    """Recover a full phase vector relative to this home from direct words."""
    before, after = near[h][k], near[h][(k-1) % 3]
    vector = [None]*size
    for j in range(size-2):
        offset = j if forward else -j
        t = r+offset
        heard = book[t][1]
        local = (
            slots(heard[k])[near[before].index(h)],
            slots(book[t-1][0])[(k-1) % 3],
            slots(heard[(k-1) % 3])[(near[after].index(h)-1) % 3],
        )
        for i, x in enumerate(local):
            pos = (i-offset) % size
            value = -x if offset % 2 else x
            if not x or vector[pos] not in (None, value):
                raise BrokenClock("Broken reference circuit")
            vector[pos] = value
    if None in vector:
        raise ValueError("Incomplete phase")
    return tuple(vector)


def stamp(near, h, k, book, r, sizes):
    """k marks the event slot. The two tag clocks use only the other slots."""
    forward = r == 1
    phase = tuple(book[t][1][(k+1) % 3][0]
                  for t in ((2, 3) if forward else (r-1, r)))
    if forward:
        phase = quarter(phase, -2)
    other = sorted((i for i in range(3) if i != k), key=lambda i: (-sizes[3*h+i], i))
    vectors = [ring_phase(near, h, i, book, r, sizes[3*h+i], forward) for i in other]
    return Stamp(phase, *vectors)
