"""Exact Duet pulse route weights from the delivered L0 contact graph."""

from fractions import Fraction
from functools import cache
from itertools import pairwise
from ..row_04 import pulse

TREES = 5_184_000


@cache
def graph():
    reports, delivery = pulse.delivered()
    assert delivery["recipients"] == 20
    neighbours = [set() for _ in range(20)]
    for moved, homes, *_ in reports:
        if not moved:
            i, j = homes
            neighbours[i].add(j)
            neighbours[j].add(i)
    assert all(len(row) == 3 for row in neighbours)
    return tuple(tuple(sorted(row)) for row in neighbours)


@cache
def edges():
    return tuple((i, j) for i, row in enumerate(graph()) for j in row if i < j)


@cache
def completions(deleted):
    """Principal cofactor on the remaining vertices via exact Bareiss elimination."""
    assert deleted > 0
    adj = graph()
    sites = [i for i in range(len(adj)) if not deleted & (1 << i)]
    if not sites:
        return 1
    # The diagonal still includes edges to the contracted path.
    a = [[3 if i == j else -int(j in adj[i]) for j in sites] for i in sites]
    previous = 1
    for k, row in enumerate(a[:-1]):
        pivot = row[k]
        assert pivot > 0
        for i in range(k + 1, len(a)):
            x = a[i]
            for j in range(k + 1, len(a)):
                x[j], rest = divmod(x[j] * pivot - x[k] * row[j], previous)
                assert not rest
        previous = pivot
    return a[-1][-1]


def routes(u, v):
    """Yield each simple vertex tuple and its numerator over TREES, shortest or longer."""
    adj = graph()
    if u == v or u not in range(len(adj)) or v not in range(len(adj)):
        raise ValueError("Choose distinct homes")

    def visit(path, deleted):
        i = path[-1]
        if i == v:
            yield path, completions(deleted)
            return
        for j in adj[i]:
            if not deleted & (1 << j):
                yield from visit((*path, j), deleted | (1 << j))

    yield from visit((u,), 1 << u)


def field(path):
    """Unit double moving i to j gives a negative gain when i is lower."""
    return {(min(i, j), max(i, j)): (1 if j < i else -1) for i, j in pairwise(path)}


def mean_field(u, v):
    """All thirty signed means, including zeroes, indexed by ascending pairs."""
    total = dict.fromkeys(edges(), 0)
    mass = 0
    for path, n in routes(u, v):
        mass += n
        for edge, gain in field(path).items():
            total[edge] += gain * n
    assert mass == TREES
    return {edge: Fraction(x, TREES) for edge, x in total.items()}
