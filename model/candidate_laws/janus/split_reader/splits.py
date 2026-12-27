"""Recover weighted convex cuts of the contact metric from decoded neighbours."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

from ..fields.readings import distance


def _edges(graph):
    return ((i, j) for i, row in enumerate(graph) for j in row if i < j)


def _cuts(graph, d):
    """Enumerate both convex sides by fixing an edge across the cut."""
    ids = range(len(graph))
    homes = frozenset(ids)
    interval = [[frozenset(k for k in homes if d[i][k] + d[k][j] == d[i][j])
                 for j in ids] for i in ids]
    cuts = set()

    def close(side):
        pending = list(side)
        while pending:
            i = pending.pop()
            extra = set().union(*(interval[i][j] for j in side)) - side
            pending.extend(extra)
            side = side | extra
        return side

    def extend(a, b):
        a, b = close(a), close(b)
        if a & b:
            return
        free = homes - a - b
        if not free:
            cuts.add(b if 0 in a else a)  # Keep one representative per complement pair.
            return
        h = min(free)
        extend(a | {h}, b)
        extend(a, b | {h})

    for i, j in _edges(graph):
        # If k is nearer i, a shortest k-to-j path passes through i.
        # Putting k with j would violate convexity. Only ties remain free.
        extend(frozenset(k for k in homes if d[i][k] < d[j][k]),
               frozenset(k for k in homes if d[j][k] < d[i][k]))
    return sorted(cuts, key=sorted)


def decompose(graph):
    """Solve the unit-edge equations exactly and verify every distance.

    Any positive cut in an exact representation is convex on both sides.
    Otherwise a shortest path would cross it and return for a strictly
    positive excess over the sum separating the endpoints.
    """
    d = distance(graph)
    cuts = _cuts(graph, d)
    basis = {}
    for i, j in _edges(graph):
        row = [Fraction((i in side) != (j in side)) for side in cuts] + [Fraction(1)]
        for col in range(len(cuts)):
            if not row[col]:
                continue
            if col not in basis:
                basis[col] = [x / row[col] for x in row]
                break
            row = [x - row[col]*y for x, y in zip(row, basis[col], strict=True)]
        else:
            if row[-1]:
                raise ValueError("Inconsistent edge weights")
    if len(basis) != len(cuts):
        raise ValueError("Dependent cut columns")

    weights = {}
    for col in reversed(range(len(cuts))):
        row = basis[col]
        value = row[-1] - sum(row[k]*w for k, w in weights.items())
        if value <= 0:
            raise ValueError("Nonpositive cut weight")
        weights[col] = value
    result = {side: weights[k] for k, side in enumerate(cuts)}
    for i, j in combinations(range(len(graph)), 2):
        if sum(w for side, w in result.items() if (i in side) != (j in side)) != d[i][j]:
            raise ValueError("Cut sum disagrees with contact distance")
    return result


def words(n, metric, weight):
    """Encode side memberships. Orientations and column order are conventional."""
    sides = [side for side, w in metric.items() if w == weight]
    return [sum(1 << k for k, side in enumerate(sides) if i in side) for i in range(n)]


def quotient(graph, metric):
    """Collapse equal half-weight words and retain adjacency between classes."""
    labels = words(len(graph), metric, Fraction(1, 2))
    index = {x: j for j, x in enumerate(sorted(set(labels)))}
    result = [set() for _ in index]
    for i, j in _edges(graph):
        a, b = index[labels[i]], index[labels[j]]
        if a != b:
            result[a].add(b)
            result[b].add(a)
    return [sorted(row) for row in result]


def port_table(graph):
    """Hamming distances of the twelve fivefold words, up to simultaneous relabelling."""
    metric = decompose(graph)
    counts = Counter(words(len(graph), metric, 1))
    if Counter(counts.values()) != {1: 20, 5: 12}:
        raise ValueError("Expected twenty singletons and twelve fivefold words")
    ports = sorted(x for x, count in counts.items() if count == 5)
    return [[(x ^ y).bit_count() for y in ports] for x in ports]
