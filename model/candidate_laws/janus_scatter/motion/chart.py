"""The arriving signs as a set of negative contact addresses."""

from collections import Counter
from itertools import combinations


def links(near):
    return tuple(3*j+near[j].index(h) for h, row in enumerate(near) for j in row)


def advance(edges, arrival, fixed=False):
    """Continue each arrival through the other contact in the chosen sense."""
    count = Counter(x//3 for x in arrival)

    def output(x):
        home, k = divmod(x, 3)
        turn = 1 if fixed or count[home] == 1 else -1
        return edges[3*home+(k+turn) % 3]

    return tuple(sorted(map(output, arrival)))


def track(edges, arrival, fixed=False):
    history = [arrival]
    for _ in range(11):
        history.append(advance(edges, history[-1], fixed))
    return tuple(history)


def schedule(near, frames):
    edges = links(near)
    for i, frame in enumerate(frames):
        h, shift = frame[0]
        pair = tuple(3*h+(shift+k) % 3 for k in (1, 2))
        phases = track(edges, tuple(sorted(pair)))[:-1]
        for j, first in enumerate((*phases, (pair[0],), (pair[1],), ())):
            yield 44320000+14*i+j, sorted(edges[x] for x in first), first


def periods(edges):
    """Formal pair orbits. Counts are cycles, grouped by length and homes visited."""
    result = Counter()
    unseen = set(combinations(range(len(edges)), 2))
    while unseen:
        start = next(iter(unseen))
        length, visited, pair = 0, set(), start
        while True:
            unseen.remove(pair)
            length += 1
            visited.update(x//3 for x in pair)
            pair = advance(edges, pair)
            if pair == start:
                break
        result[length, len(visited)] += 1
    return [[r, n, count] for (r, n), count in sorted(result.items())]


def mask(history, group):
    """Bit h is set for a negative product at h. No multiplicity or slot."""
    out = []
    for row in history:
        word = 0
        for address in row:
            h = address//3
            if h in group:
                word ^= 1 << h
        out.append(word)
    return tuple(out)


def windows(edges, groups):
    """Construct the tables before matching any reading."""
    charts = [{}, {}]
    for k in range(3):
        for opening in combinations(range(len(edges)), k):
            for fixed in (False, True):
                history = track(edges, opening, fixed)
                for table, group in zip(charts, groups, strict=True):
                    key = mask(history[:-1], group)
                    table.setdefault(key, []).append((opening, fixed, history[-1]))
    for width in (5, 8):
        shorter = [{}, {}]
        for table, prefix in zip(charts, shorter, strict=True):
            for key, choices in table.items():
                prefix.setdefault(key[:width], []).extend(choices)
        yield width, shorter
    yield 11, charts


def verdict(table, reading, known_rule=None):
    """Return all possible openings, rules and forecasts, separately."""
    rows = [row for row in table.get(reading, ()) if known_rule is None or row[1] == known_rule]
    if not rows:
        raise ValueError("No compatible history")
    return tuple(map(set, zip(*rows, strict=True)))
