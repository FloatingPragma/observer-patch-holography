"""Recover pre-reunion occupation from readiness rates outside a face."""

from functools import lru_cache
from fractions import Fraction
from itertools import combinations
import json

import numpy as np
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from . import echo, echo_clocks

PAIRS = tuple(combinations(range(20), 2))
FACE = frozenset(range(10, 15))
HOMES = tuple(i for i in range(20) if i not in FACE)
# Four further edges and the ten sides of the intervening ring.
READ = (
    (0, 1),
    (0, 4),
    (2, 9),
    (3, 8),
    (5, 15),
    (5, 19),
    (6, 15),
    (6, 16),
    (7, 16),
    (7, 17),
    (8, 17),
    (8, 18),
    (9, 18),
    (9, 19),
)
P = echo_clocks.P
GAP = 1 - echo_clocks.Q / P


@lru_cache(maxsize=1)
def contacts():
    _, neighbours = echo.archive()
    assert all(len(s) == 3 for s in neighbours)
    return tuple(tuple(sorted(s)) for s in neighbours)


def links():
    graph = contacts()
    return tuple((i, j) for i, j in PAIRS if i in graph[j])


def diagonal():
    return [k for k, p in enumerate(PAIRS) if FACE.issuperset(p) and p not in links()]


@lru_cache(maxsize=1)
def inverse():
    """Solve 30 columns over the integers and check the exact product."""
    graph = contacts()
    assert set(READ) <= set(links()) and FACE.isdisjoint(sum(READ, ()))
    matrix = []
    for i, j in PAIRS:
        if j in graph[i]:
            continue
        row = [0] * 190
        row[PAIRS.index((i, j))] = 6
        for a, b in ((i, j), (j, i)):
            for h in graph[a]:
                row[PAIRS.index(tuple(sorted((b, h))))] -= 1
        matrix.append(row)
    assert len(matrix) == 160
    matrix.append([1] * 190)
    matrix.extend([[int(i in p) for p in PAIRS] for i in HOMES])
    matrix.extend([[int(p == e) for p in PAIRS] for e in READ])
    a = DomainMatrix.from_list(matrix, ZZ).to_sparse()
    rhs = DomainMatrix.from_list(
        [[int(k == j + 160) for j in range(30)] for k in range(190)], ZZ
    ).to_sparse()
    numerator, den = a.solve_den(rhs, method="rref")
    assert den and (a * numerator - rhs * den).is_zero_matrix
    # The 30 independent columns exhaust the harmonic space by the
    # maximum principle on its 30 boundary values.
    return (numerator.to_Matrix() / int(den)).as_immutable()


@lru_cache(maxsize=1)
def coefficients():
    values = np.array(inverse(), dtype=float)
    values.setflags(write=False)
    return values


def gain(shared):
    return GAP if shared else GAP**2


def decode(singles, products, shared):
    """Inputs are means of 1-X/p and of paired products on load contacts."""
    if np.shape(singles) != (15,) or np.shape(products) != (14,):
        raise ValueError("Expected 15 means and 14 product means")
    y = np.concatenate(
        ([1], np.asarray(singles) / GAP, np.asarray(products) / gain(shared))
    )
    if y.shape != (30,) or not np.isfinite(y).all():
        raise ValueError("Expected 15 means and 14 product means")
    return coefficients() @ y


def ring_lower_bound(steps=64):
    """Positive partial sum for visits to the ten edges, Duet Shared only."""
    positions = {p: k for k, p in enumerate(PAIRS)}
    graph = contacts()
    moves = [
        [
            positions[tuple(sorted((b, c)))]
            for a, b in (p, p[::-1])
            for c in graph[a]
            if c != b
        ]
        for p in PAIRS
    ]
    target = [int(p in READ[4:]) for p in PAIRS]
    ways = target.copy()
    scale = 1
    for _ in range(steps):
        scale *= 6
        ways = [
            scale * flag + sum(ways[h] for h in row)
            for flag, row in zip(target, moves, strict=True)
        ]
    return Fraction(min(ways[positions[e]] for e in links()), 19 * scale)


def identify(ring_sum, error):
    """Return a law name only when exactly one proved range is possible."""
    if not np.isfinite([ring_sum, error]).all() or error < 0:
        raise ValueError("Check the measured rate and error")
    possible = []
    for name, lo, hi in (
        ("duet", 0, 3 / (19 * 32**2)),
        ("duet_shared", 1 / (64 * 33), 3 / (19 * 32)),
    ):
        if ring_sum + error >= lo and ring_sum - error <= hi:
            possible.append(name)
    return tuple(possible)


def ring_score(records):
    """Unnormalised score of one release, with only outside load reports."""
    from math import fsum

    def terms():
        for i, j, x, y in records:
            if (
                tuple(sorted((i, j))) not in READ[4:]
                or x not in (0, 1)
                or y not in (0, 1)
            ):
                raise ValueError("Expected two answers on a ring edge")
            yield (1 - x / P) * (1 - y / P)

    return fsum(terms())


def risk_bound(n):
    """One-sided Cantelli bound with a common second moment over launches."""
    if not isinstance(n, int) or n < 1:
        raise ValueError("Expected a positive number of independent releases")
    edge = Fraction(13, 600)
    empty = Fraction(1, 40)
    g = Fraction(1, 32)
    assert Fraction(40, 41) ** 2 * (1 - g) / 600 > Fraction(1, 660)
    assert 19 * 660 / (6 * (1 - g)) < 2160
    assert ring_lower_bound() > Fraction(51, 2000)
    low = edge * 1900 * Fraction(51, 2000 * 33)
    high = edge * 2160 * Fraction(3, 19) * g**2
    threshold = Fraction(39, 2000)
    gap = Fraction(12, 1000)
    assert high + gap < threshold < low - gap
    square = 10 * empty**2 + 4 * empty * g + Fraction(3, 19) * g
    future = edge * g * 660 / (2 * (1 - g))
    var = Fraction(4, 5)
    assert edge * 2160 * square + 2 * future**2 < var
    return var / (var + n * gap**2)


def decide(scores):
    """Binary comparison, conditional on one of the two declared laws."""
    from math import fsum

    bound = risk_bound(len(scores))
    if not np.isfinite(scores).all():
        raise ValueError("Expected a finite sum for each release")
    name = "duet_shared" if fsum(scores) / len(scores) >= 0.0195 else "duet"
    return name, bound


def forward(shared):
    """Direct release calculation for each of the 30 pure launch edges.

    Count both directed reunions. The only possible actions before the stop
    are payments from a holder. Use p*q as the common rate unit.
    """
    edges = links()
    locations = {p: k for k, p in enumerate(PAIRS)}
    loss = np.zeros((190, 190))
    z = echo_clocks.Q / P
    for i, pair in enumerate(PAIRS):
        for edge in edges:
            for donor, dest in (edge, edge[::-1]):
                if donor not in pair:
                    continue
                if dest in pair:
                    loss[i, i] += 1 if shared else z
                else:
                    other = pair[1 - pair.index(donor)]
                    k = locations[tuple(sorted((other, dest)))]
                    loss[i, i] += 1
                    loss[i, k] -= 1
    initial = np.eye(190)[[locations[e] for e in edges]]
    counts = np.linalg.solve(loss.T, initial.T).T
    return counts / counts.sum(axis=1, keepdims=True)


def meter(shared):
    """Average over the four possible answer words, without using the inverse."""
    occ = np.array([[h in p for h in range(20)] for p in PAIRS], int)
    z = echo_clocks.Q / P
    singles = 1 - z ** occ[:, HOMES]
    products = []
    for i, j in READ:
        a, b = z ** occ[:, i], z ** occ[:, j]
        first, second = P * a, P * b
        both = P**2 * (np.minimum(a, b) if shared else a * b)
        words = np.array([1 - first - second + both, first - both, second - both, both])
        assert np.min(words) >= 0
        low = 1 - 1 / P
        products.append(np.array([1, low, low, low**2]) @ words)
    return singles, np.array(products).T


def report(shared):
    visits = forward(shared)
    singles, products = meter(shared)
    recovered = np.array([decode(r @ singles, r @ products, shared) for r in visits])
    delta = np.max(np.abs(recovered - visits))
    assert delta < 1e-9
    d = diagonal()
    weights = coefficients()
    a = weights[d].sum(axis=0)
    # Worst-case effect of independent bounded errors in the 29 input means.
    influence = np.column_stack(
        (weights[:, 1:16] / GAP, weights[:, 16:] / gain(shared))
    )
    ring = (visits @ products[:, 4:]).sum(axis=1)
    assert ring_lower_bound() > Fraction(1, 64)
    return dict(
        ring_interval=[float(ring.min()), float(ring.max())],
        max_recovery_error=float(delta),
        diagonal_probability=(visits[:, d].sum(axis=1)).tolist(),
        diagonal_error_gain=float(np.linalg.norm(influence[d].sum(axis=0), ord=1)),
        largest_error_gain=float(np.abs(influence).sum(axis=1).max()),
        diagonal_weights=[float(a[i]) for i in (0, 1, 6, 11, 20)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(json.dumps({"duet": report(False), "duet_shared": report(True)}))
