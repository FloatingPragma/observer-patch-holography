"""Exact finite sign and polynomial certificate for SIX.md."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product, permutations, combinations_with_replacement
from math import gcd, lcm, comb, isqrt


def add(*terms):
    out = [0] * max(map(len, terms))
    for a in terms:
        for i, value in enumerate(a):
            out[i] += value
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def scale(a, c):
    return [v * c for v in a]


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        if v:
            for j, w in enumerate(b):
                if w:
                    out[i + j] += v * w
    return out


def square(a):
    return mul(a, a)


def combine(weights, polynomials):
    return add(*(scale(p, c) for p, c in zip(polynomials, weights)))


def clear(a):
    den = lcm(*(v.denominator for v in a))
    return [int(v * den) for v in a], den


@lru_cache(None)
def basis(degree, i):
    return tuple(
        comb(degree - i, j - i) * 5 ** (degree - i) for j in range(i, degree + 1)
    )


def positive(p):
    """Multiply p(z/(5+5z)) by [5(1+z)]^degree."""
    if not p or min(p) >= 0:
        return True
    d = len(p) - 1
    out = [0] * (d + 1)
    for i, c in enumerate(p):
        if c:
            for j, b in enumerate(basis(d, i), i):
                out[j] += c * b
    return min(out) >= 0


def root_bounds(poly, order=18):
    """Root with positive first coefficient. All bounds checked by squaring."""
    i = next(i for i, c in enumerate(poly) if c)
    assert i % 2 == 0
    A = poly[i:] + [0] * (order + 2)
    P = [F(isqrt(A[0]))]
    assert P[0] ** 2 == A[0]
    for k in range(1, order + 1):
        P.append((A[k] - sum(P[j] * P[k - j] for j in range(1, k))) / (2 * P[0]))
    for err in (10**k for k in range(1, 24)):
        lo, hi = P + [-err], P + [err]
        if (
            positive(clear(lo)[0])
            and positive(clear(add(A, scale(square(lo), -1)))[0])
            and positive(clear(add(square(hi), scale(A, -1)))[0])
        ):
            print("root enclosure", i // 2, order, err)
            return [0] * (i // 2) + lo, [0] * (i // 2) + hi
    raise ArithmeticError("failed to enclose root")


def rank(rows):
    pivots = {}
    for row in rows:
        row = list(row)
        for i, pivot in pivots.items():
            if row[i]:
                row = [pivot[i] * u - row[i] * v for u, v in zip(row, pivot)]
        if any(row):
            pivots[next(i for i, x in enumerate(row) if x)] = row
    return len(pivots)


def rays():
    signs = [(1,) + s for s in product((-1, 1), repeat=5)]
    patterns = []
    for n in combinations_with_replacement(range(4), 6):
        if gcd(*n) != 1:
            continue
        rows = [s for s in signs if sum(i * j for i, j in zip(n, s)) == 0]
        if rank(rows) == 5:
            patterns.append(n)

    def orient(values):
        return (
            tuple(-v for v in values)
            if next((v for v in values if v), 1) < 0
            else values
        )

    out = set()
    for pattern in patterns:
        for order in set(permutations(pattern)):
            for s in signs:
                a, g, b, h, c, k = [i * j for i, j in zip(order, s)]
                out.add(orient((a, b + h, c + k)) + orient((g, b - h, c - k)))
    assert len(patterns) == 7 and len(out) == 1635
    print(len(patterns), "patterns,", len(out), "support tests")
    return sorted(out)


# Polynomial numerators with common denominator L.
L = mul(mul([1, 0, 0, 0, 1], [1, 0, 1]), [100, 0, 49])
C = mul(mul([1, 0, 0, 0, -1], [1, 0, 1]), [100, 0, 49])
B1 = mul(mul([1, 0, 0, 0, -1], [1, 0, -1]), [100, 0, 49])
B2 = mul(mul([1, 0, 0, 0, -1], [1, 0, 1]), [100, 0, -49])
S = mul(mul([0, 0, 2], [1, 0, 1]), [100, 0, 49])
V1 = [0, 0, 0, 400, 0, 196]
V2 = [0, 0, 0, 280, 0, 280]
base = [L, C, B1, B2, mul(L, [0, 0, 1]), mul(L, [0] * 6 + [1])]


def norm2(u, v):
    return add(square(combine(u, [C, B1, B2])), square(combine(v, [S, V1, V2])))


radicands = [
    norm2((1, -1, 0), (0, 1, 0)),
    norm2((1, 0, -1), (0, 0, 1)),
    norm2((1, 1, 1), (1, 0, 0)),
]


def masses():
    # Coefficients of 1,C,B1,B2,t^2,t^6,H1,H2,R.
    def unit(i):
        return tuple(F(int(i == j)) for j in range(9))

    def lin(*pairs):
        return tuple(sum(F(c) * v[j] for c, v in pairs) for j in range(9))

    one, c, b1, b2, d, cube, h1, h2, r = map(unit, range(9))
    p = lin((F(1, 2), one), (F(-1, 2), c))
    d1 = lin((2, one), (-1, c), (-1, b1), (-1, h1))
    d2 = lin((2, one), (-1, c), (-1, b2), (-1, h2))
    cost = lin((1, r), (-1, c), (-1, b1), (-1, b2), (-1, d1), (F(-1, 2), d2))
    a = lin((F(1, 4), cost))
    q = lin((F(7, 10), cube))
    common = lin((F(1, 2), d))
    left = lin((1, a), (1, q))
    right = lin((1, a), (-1, q))
    w1 = lin((1, h1), (-2, a), (-2, left), (-2, p), (F(1, 2), d1))
    w2 = lin((1, h2), (-2, a), (-2, right), (-2, p), (F(1, 2), d2))
    rows = [
        (1, -1, -1, a),
        (1, -1, 0, left),
        (1, 0, -1, right),
        (1, 0, 0, common),
        (1, 0, 1, lin((1, w1), (-1, right), (-1, common))),
        (1, 1, 0, lin((1, w2), (-1, left), (-1, common))),
        (-1, -1, -1, lin((1, p), (F(-1, 4), d2))),
        (-1, -1, 1, lin((F(1, 4), d2), (F(-1, 4), d1))),
        (-1, 1, 1, lin((F(1, 4), d1))),
    ]
    rows.append((1, 1, 1, lin((1, one), *((-1, row[-1]) for row in rows))))
    for k, target in enumerate([one, c, b1, b2, cost]):
        coeffs = [
            (1, J, J * b, J * z, int(J == 1) * ((b == -1) + (z == -1)))[k]
            for J, b, z, _ in rows
        ]
        assert lin(*zip(coeffs, [r[-1] for r in rows])) == target
    return rows


def check(bounds):
    rows = masses()
    lower = [pair[0] for pair in bounds]
    upper = [pair[1] for pair in bounds]
    polynomials = base + lower + upper
    den = lcm(*(a.denominator for p in polynomials for a in p))
    polys = [[int(a * den) for a in p] for p in polynomials]

    def bound(vector):
        coeffs, f = clear(vector)
        tail = coeffs[6:]
        values = coeffs[:6] + [max(0, a) for a in tail] + [min(0, a) for a in tail]
        return combine(values, polys), den * f

    for _, _, _, mass in rows:
        assert positive(bound(mass)[0])
    print("10 weights nonnegative")
    scaled = [[int(x * 40) for x in mass] for _, _, _, mass in rows]
    assert all(
        k == x * 40 for v, (_, _, _, mass) in zip(scaled, rows) for k, x in zip(v, mass)
    )
    failures = []
    for ray in rays():
        a, b, c, g, h, k = ray
        support = []
        for _, u, v, _ in rows:
            fixed = abs(a + b * u + c * v)
            terms = [
                max(fixed, abs(g + h * i * (u == 0) + k * j * (v == 0)))
                for i, j in product((-1, 1), repeat=2)
            ]
            support.append(sum(terms))
        coeffs = combine(support, scaled)
        rhs = norm2(ray[:3], ray[3:])
        # A single radical on the left can be checked directly.
        nz = [i for i, a in enumerate(coeffs) if a]
        if len(nz) == 1 and nz[0] >= 6 and coeffs[nz[0]] > 0:
            h0 = nz[0]
            assert positive(
                add(scale(radicands[h0 - 6], coeffs[h0] ** 2), scale(rhs, -(160**2)))
            )
            continue
        q, f = bound(coeffs + [0] * (9 - len(coeffs)))
        if not positive(q) or not positive(
            add(square(q), scale(rhs, -((160 * f) ** 2)))
        ):
            failures.append(ray)
    if failures:
        print(len(failures), "failures", failures[:10])
        raise ArithmeticError("support check failed")
    print("All support tests passed")


def strict_price(initial_bounds):
    # Compare the simultaneous optimum with separate analytical minima.
    norms = [norm2((1, 2, 0), (1, 0, 0)), norm2((1, 0, 2), (1, 0, 0))]
    bounds = initial_bounds + [root_bounds(p) for p in norms]
    (a, _), (b, B), (r, _), (r1, R1), (r2, R2) = bounds

    def strict(q):
        p, _ = clear(q)
        assert positive(p) and sum(c * 5**i for i, c in enumerate(reversed(p))) > 0

    d1 = add(scale(L, 2), scale(C, -1), scale(B1, -1), scale(a, -1))
    d2 = add(scale(L, 2), scale(C, -1), scale(B2, -1), scale(b, -1))
    gap = add(B1, scale(B2, -1), a, scale(B, -1))
    strict(add(gap, scale(r, 4), scale(R1, -2), scale(R2, -2)))
    for lower, delta, z in [(r1, d1, B1), (r2, d2, B2)]:
        strict(add(scale(lower, 2), scale(C, -2), scale(z, -4), scale(delta, -3)))
    print("Both one-pair bounds positive and simultaneous price strictly larger")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    initial = [root_bounds(p) for p in radicands]
    check(initial)
    strict_price(initial)
