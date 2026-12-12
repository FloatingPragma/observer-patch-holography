"""Exact isolated prices on the regular honeycomb, via triangular walk identities."""

from functools import cache

import sympy as sp

from .. import kinetic as k

U = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]


def orbit(a, b):
    return tuple(sorted((abs(a), abs(b), abs(a + b)))[:2])


@cache
def scalar(n):
    """L and T from the electrical proof, E11 from a convergent integral."""
    pairs = [(i, j) for i in range(n + 1) for j in range(i, n + 1 - i)]
    v = sp.symbols(f"x:{len(pairs)}")
    e = dict(zip(pairs, v, strict=True))
    eq = [e[0, 0], e[1, 1] - sp.Rational(1, 3) + Z]
    for i, j in pairs:
        if i + j == n:
            continue
        neighbours = [e[orbit(i + a, j + b)] for a, b in U]
        eq += [
            6 * e[i, j] - sum(neighbours) - int(i + j == 0),
            sum((i * b - j * a) * w for (a, b), w in zip(U, neighbours, strict=True)),
        ]
    (ans,) = sp.linsolve(eq, v)
    return dict(zip(pairs, ans, strict=True))


Z = sp.Symbol("z")


@cache
def kernel():
    sites, edges, extra = k.inventory()
    e = scalar(12)

    def entry(x, y):
        h = x[0] % 3 - y[0] % 3
        a, b = [u // 3 - v // 3 for u, v in zip(x, y, strict=True)]
        return e[orbit(a, b)] + e[orbit(a + h, b)] + e[orbit(a, b + h)]

    return sp.Matrix([[entry(x, y) for y in sites] for x in sites])


def charges(word):
    return tuple(k.CHARGE_THIRDS[x] for x in word)


@cache
def price(q):
    qv = sp.Matrix(q)
    val = (qv.T * kernel() * qv)[0] / 108
    assert val.free_symbols <= {Z}
    return sp.expand(val)


def component():
    sites, edges, extra = k.inventory()
    start = (k.r.LOWER, k.r.BLUE, k.r.RED, k.r.LOWER) + extra
    value = price(charges(start))
    seen, todo = {start}, [start]
    departures = {}
    while todo:
        w = todo.pop()
        for i, j in edges:
            if w[i] == w[j]:
                continue
            v = list(w)
            v[i], v[j] = v[j], v[i]
            v = tuple(v)
            if v in seen:
                continue
            diff = price(charges(v)) - value
            if diff == 0:
                assert all(x == k.UPPER for x in v[16:])
                seen.add(v)
                todo.append(v)
            else:
                departures[charges(w), i, j] = diff
    return sorted(seen), departures
