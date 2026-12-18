"""Certify a sign for every input on the six-single span, including entangled surroundings."""

from collections import defaultdict
from itertools import product

from flint import acb, arb, ctx

from . import fork


def blocks():
    """Equal inventory and equal charge minus outward flux are necessary for interference."""
    table = defaultdict(list)
    for w in product(range(1, 5), repeat=4):
        key = (tuple(sorted(w)), w[0] == 4, w[3] == 4)
        table[key].append(w)
    return list(table.values())


def column(interior, gate, idle, mark):
    word, fields = fork.launch(interior)
    terms = {(word, fields, 0, 0): acb(1)}
    for j in range(6):
        terms = fork.evolve(terms, j, gate, idle)
    opening = fork.group(terms, 2 if mark else 0)
    answers = fork.returning(opening, gate, idle)
    # A and B have identical output coordinates. Only A completes the interchange.
    a, b = {}, {}
    for (w, f, m, tag), z in answers.items():
        (a if m else b)[w, f, tag & 2] = z
    return a, b


def inner(a, b):
    return sum((value.conjugate() * b[k] for k, value in a.items() if k in b), acb(0))


def matrix(columns):
    return [[inner(a, d) + inner(b, c) for c, d in columns] for a, b in columns]


def certify(h, margin):
    """Eliminate successive positive pivots from the Hermitian difference minus margin I."""
    a = [row.copy() for row in h]
    n = len(a)
    for i in range(n):
        pivot = a[i][i].real - margin
        if not pivot > 0:
            raise ValueError("A positive pivot was not established")
        for j in range(i + 1, n):
            factor = a[j][i] / pivot
            for k in range(i + 1, n):
                a[j][k] -= factor * a[i][k]


def all_inputs():
    with ctx.workprec(144):
        gate, idle = fork.prices()
        for block in blocks():
            # Only simultaneous relabellings of positive colours are used.
            if not block[0].count(1) >= block[0].count(2) >= block[0].count(3):
                continue
            h = matrix([column(w, gate, idle, True) for w in block])
            certify(h, arb("0.000852"))


EXAMPLE = (((1, 1, 1, 2), 0.5), ((1, 1, 2, 1), -0.5 - 0.5j), ((1, 2, 1, 1), -0.5))


def counterexample(mark):
    with ctx.workprec(144):
        gate, idle = fork.prices()
        h = matrix([column(w, gate, idle, mark) for w, z in EXAMPLE])
        terms = [acb(z.real, z.imag) for w, z in EXAMPLE]
        return sum(x.conjugate() * h[i][j] * y
                   for i, x in enumerate(terms) for j, y in enumerate(terms)).real
