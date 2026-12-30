"""Identify the finite frame action and check the phase-independent rank test."""

import ast
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

LAW = Path(__file__).resolve().parents[6]
I = tuple(range(5))


def then(p, q):
    return tuple(q[i] for i in p)


def inverse(p):
    return tuple(p.index(i) for i in I)


def conjugate(x, p):
    return then(then(inverse(p), x), p)


def constant(source, name):
    statements = ast.parse((LAW / source).read_text(encoding="utf-8")).body
    return next(
        ast.literal_eval(s.value) for s in statements
        if isinstance(s, ast.Assign) and getattr(s.targets[0], "id", None) == name
    )


def compare_ports(a, b, directions):
    # Compare AFTER decoding. Rebuild the proper cyclic order from the cell itself.
    labels = constant("ports.py", "LEAN")
    around = {i: {} for i in range(12)}
    for face in constant("screen.py", "FACES"):
        i, j, k = map(labels.index, face)
        for u, v, w in ((i, j, k), (j, k, i), (k, i, j)):
            around[u][v] = w
    assignment = {0: a, 1: then(b, b)}
    for _ in range(12):
        for i, cycle in around.items():
            for j, k in cycle.items():
                if i in assignment and j in assignment:
                    turn = conjugate(assignment[j], assignment[i])
                    assert assignment.setdefault(k, turn) == turn
    assert len(assignment) == 12 and set(assignment.values()) == directions
    for i, x in assignment.items():
        assert inverse(x) == assignment[labels.index(11 - labels[i])]
        for j, y in assignment.items():
            t = then(x, y)
            order_three = t != I and then(then(t, t), t) == I
            assert order_three == (j in around[i])
    return assignment


def verify(maps):
    actions = set(maps)
    even = {p for p in permutations(I)
            if sum(i > j for i, j in combinations(p, 2)) % 2 == 0}
    assert actions == even
    assert all({(p[i], p[j]) for p in actions} == set(permutations(I, 2))
               for i, j in combinations(I, 2))
    a, b = (1, 2, 4, 0, 3), (1, 3, 0, 4, 2)
    directions = {conjugate(a, p) for p in actions}
    assert len(directions) == 12 and b not in directions
    for size, distinct in enumerate((4, 9, 12), 1):
        for inputs in combinations(I, size):
            assert len({tuple(p[i] for i in inputs) for p in directions}) == distinct
    ports = compare_ports(a, b, directions)

    # ABBA and BAAB represent two different commuting half turns with a common fix.
    half = [then(then(p, then(q, q)), p) for p, q in ((a, b), (b, a))]
    h, k = half
    assert then(h, h) == then(k, k) == I and then(h, k) == then(k, h)
    assert h != k and h[4] == k[4] == 4 and all(t.count(4) == 1 for t in half)
    assert all(sum(x == y for x, y in zip(t, I)) == 1 for t in half)

    # Minimum eigenvalue of the averaged squared-entry matrix, then mean error.
    diagonal = Fraction(2, 5)**2
    off = (Fraction(2, 5) - diagonal) / 4
    gap = diagonal - off
    assert gap == Fraction(1, 10)
    assert 2 * gap**2 / (8 * 5) == Fraction(1, 2000)
    print("60 even permutations. First observed prefix by port:",
          [maps.index(ports[i]) for i in range(12)])
    return ports
