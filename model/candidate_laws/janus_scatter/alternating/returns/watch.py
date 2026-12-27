"""Stress the return clock. Separate endpoint readings, a local monitor and a pooled audit."""

from . import clocks
from ..echo import chart


def label(options, actual):
    if not options:
        return "empty"
    if actual not in options:
        return "wrong_single" if len(options) == 1 else "wrong_multiple"
    return "correct" if len(options) == 1 else "tie"


def regular(book, k, r, s):
    slot = (k+1) % 3
    return all(book[t][1][slot][0] == -book[t-2][1][slot][0] for t in range(r+1, s+1))


def intact(book, wiring, k, r, s, vectors):
    """Only show the interval reader a warning, never the number of records."""
    if not regular(book, k, r, s):
        return False
    for t in range(r+1, s+1):
        inputs = chart.inputs(book, wiring, t)
        if any(inputs[j] != clocks.rotate(tags, t-r)[0] for j, tags in vectors.items()):
            return False
    return True


def certified(frames, refs, r, s):
    """A comparison across homes from the earliest window used on each ring."""
    for ring in refs:
        previous = None
        for t in range(r-len(ring)+3, s+1):
            values = tuple(frames[t-1][x] for x in ring)
            if not all(values) or (previous and values != clocks.rotate(previous, 1)):
                return False
            previous = values
    return True


def evaluate(near, sizes, book, wiring, h, k, r, s):
    """The first two results use only this reader. The count between marks is withheld."""
    other = sorted([j for j in range(3) if j != k], key=lambda j: (-sizes[3*h+j], j))
    if s-r < sizes[3*h+other[0]]-2:
        return "overlap", False, None
    try:
        a, b = [clocks.stamp(near, h, k, book, t, sizes) for t in (r, s)]
    except clocks.BrokenClock:
        return "broken", False, None
    options = clocks.intervals(a, b, 11)[3]
    vectors = dict(zip(other, (a.ring, a.spare), strict=True))
    clear = intact(book, wiring, k, r, s, vectors)
    return label(options, s-r), clear, options


def audit(near, rings, sizes, books, wiring, frames, address, r, s, counts):
    h, k = divmod(address, 3)
    book = books[h]
    status, clear, options = evaluate(near, sizes, book, wiring[h], h, k, r, s)
    refs = [rings[3*h+j] for j in range(3) if j != k]
    valid = regular(book, k, r, s) and certified(frames, refs, r, s)
    if valid and status != "overlap" and (not clear or s-r not in options):
        raise ValueError("An intact reference lost the true count")
    counts[status, int(clear), int(valid)] += 1
    return options, clear
