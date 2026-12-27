"""Identify candidate contacts from per-author readings without a contact chart."""

from collections import Counter
from itertools import combinations

from ...janus import network
from ...janus_carry.trial import bit
from . import shared


def report(log, products):
    """Just the prior question axis, excluded turn if any, and optional prior product."""
    result = []
    for previous, entry in zip(log[:-2], log[1:-1], strict=True):
        q = previous.reply[1].q
        code = shared.angle(log[0].reply, entry.reply)
        result.append((min(q, network.opp[q]), code-6,
                       bit(previous.reply) if products else None))
    return result


def partners(panel):
    def possible(i, j):
        for rows in panel:
            moves = 0
            for (a, v, _), (b, w, _) in zip(rows[i], rows[j], strict=True):
                moves = (moves + (a != b)) % 5
                if moves in (v, w):
                    return False
        return True
    return [(i, j) for i, j in combinations(range(len(panel[0])), 2) if possible(i, j)]


def contribution(panel, i, j):
    """One bit per reading. Separate the five possible partial turns."""
    result = [0]*5
    mask = 1
    for rows in panel:
        count = 0
        past = []
        for (u, _, x), (v, _, y) in zip(rows[i], rows[j], strict=True):
            different = x ^ y
            if not past:
                past = [different]*3
            a, b, c = past[-3:]
            if different ^ (a != b and b != c):
                count = (count + (u != v)) % 5
            result[count] |= mask
            mask <<= 1
            past.append(different)
    return result


def subtract(bad, partial):
    # Forbid a remaining sum r if adding the proposed term gives a forbidden turn.
    return [sum(bits & bad[(r+t) % 5] for t, bits in enumerate(partial)) for r in range(5)]


def triples(panel, i):
    bad = [0]*5
    mask = 1
    for rows in panel:
        for _, v, _ in rows[i]:
            if v >= 0:
                bad[v] |= mask
            mask <<= 1
    names = [j for j in range(len(panel[0])) if i != j]
    terms = {j: contribution(panel, i, j) for j in names}
    for a, first in enumerate(names):
        one = subtract(bad, terms[first])
        for b in range(a+1, len(names)):
            second = names[b]
            two = subtract(one, terms[second])
            for third in names[b+1:]:
                if not any(two[t] & v for t, v in enumerate(terms[third])):
                    yield first, second, third


def surface(near):
    """Fill just the five and six cycles. Check the link at each vertex."""
    ring = {0}
    while True:
        grown = ring | {j for i in ring for j in near[i]}
        if ring == grown:
            break
        ring = grown
    if len(ring) != len(near):
        raise ValueError("Disconnected surface")
    faces = Counter()
    corners = Counter()

    def extend(path):
        for j in near[path[-1]]:
            if j == path[0] and len(path) in (5, 6) and path[1] < path[-1]:
                faces[len(path)] += 1
                for a, i in enumerate(path):
                    corners[i, frozenset((path[a-1], path[(a+1) % len(path)]))] += 1
            if j > path[0] and j not in path and len(path) < 6:
                extend(path + [j])

    for h, row in enumerate(near):
        if len(set(row)) != 3 or h in row or not all(h in near[j] for j in row):
            raise ValueError("Need a simple reciprocal graph of degree three")
        extend([h])
    for h, row in enumerate(near):
        if any(corners[h, frozenset(pair)] != 1 for pair in combinations(row, 2)):
            raise ValueError("Noncircular link")
    return [faces[5], faces[6], len(near) - 3*len(near)//2 + sum(faces.values())]
