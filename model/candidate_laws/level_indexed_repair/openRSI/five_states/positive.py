"""Integer certificates for the three-shift and 0101011 comparisons.

Keys are the exponents of r, s and u. All coefficients and subdivisions
are exact. A successful leaf certifies strict positivity on its orthant.
"""

from collections import Counter
from math import comb


class Poly(dict):
    def __add__(a, b):
        c = Poly(a)
        for k, v in constant(b).items():
            c[k] = c.get(k, 0) + v
        return c

    __radd__ = __add__

    def __mul__(a, b):
        c = Poly()
        for (i, j, k), x in a.items():
            for (ell, m, n), y in constant(b).items():
                q = i + ell, j + m, k + n
                c[q] = c.get(q, 0) + x * y
        return c

    __rmul__ = __mul__

    def __neg__(a):
        return a * -1

    def __sub__(a, b):
        return a + -b

    def __rsub__(a, b):
        return -a + b

    def __pow__(a, k):
        return constant(1) if k == 0 else a * a ** (k - 1)


def constant(a):
    return a if isinstance(a, Poly) else Poly({(0, 0, 0): a})


r, s, u = Poly({(1, 0, 0): 1}), Poly({(0, 1, 0): 1}), Poly({(0, 0, 1): 1})


def split(poly, axis, right):
    # Right child t=1+z. Left child t=z/(1+z), clearing denominators.
    deg = max(d[axis] for d in poly)
    out = Counter()
    for d, c in poly.items():
        n = d[axis]
        for h in range((n if right else deg - n) + 1):
            e = list(d)
            e[axis] = h if right else h + n
            out[tuple(e)] += c * comb(n, h) if right else c * comb(deg - n, h)
    return {i: c for i, c in out.items() if c}


def positive(poly, depth=0):
    """Cover the nonnegative orthant, cycling through three split axes."""
    if min(poly.values()) >= 0:
        assert poly.get((0, 0, 0), 0) > 0
        return 1
    assert depth < 10
    return sum(
        positive(split(poly, depth % 3, right), depth + 1) for right in (False, True)
    )


def prove_any(polys, depth=0):
    """Only two axes here. Different leaves may prove different alternatives."""
    if any(min(p.values()) >= 0 and p.get((0, 0, 0), 0) > 0 for p in polys):
        return 1
    assert depth < 20, depth
    return sum(
        prove_any([split(p, depth % 2, right) for p in polys], depth + 1)
        for right in (False, True)
    )


def pair_case():
    d = 11 * (1 + r) * (1 + s)
    x = 4 * (1 + r) * (1 + s)
    t = (4 + 7 * r) * (1 + s)
    b = 4 + 7 * r + 8 * s * (1 + r)
    q = x + 2 * t - d
    A = x * q - (t - x) * (b - t)
    B = b * q
    D = d * q
    X = x * q
    T = t * q
    R = 16 * B + D
    H = 16 * D * A + R * B
    # Lower-case probabilities a=A/D, b=B/D, t=T/D, x=X/D.
    # The paper uses R/(16D), H/(16D²) and Y/P for R, H and P.
    Y = B * (D - B)
    P = A * D
    checks = [
        [4 * B**3 - D * (2 * B - A) ** 2],
        [A * (X + T) - Y],
        [64 * H - (16 * D + R) ** 2],
        [H - (16 * D - R) * B - R * (D - X)],
        [H * P - Y * (16 * D * B + R * (D - B))],
        [P * X - Y * T, H - 16 * D * B - R * (D - X - T)],
    ]
    leaves = [prove_any(polys) for polys in checks]
    assert leaves == [1, 10, 2, 1, 1, 17]
    print("0101011 arithmetic, leaf counts", *leaves)


def check():
    pair_case()
    # x0=U/L and C=z/11 in the run proof. Check beta, then gamma.
    for L, U, z in [(11, 4, 1), (5, 2, 3)]:
        d = 3 * U - L + 2 * r
        a = U * d - r * s
        b = (U + r + s) * d
        q = a + 2 * b - L * d
        p = b - a
        a2 = a * q - d * p * u
        b2 = (b + d * u) * q
        d2 = d * q
        q2 = a2 + 2 * b2 - L * d2
        p2 = b2 - a2
        for step, (A, B, D, P, Q) in enumerate(
            [(a, b, d, p, q), (a2, b2, d2, p2, q2)], start=2
        ):
            # A/(LD), B/(LD), beta=P/Q.
            J = 4 * Q * (A * Q + B * P) - L * D * (Q + P) ** 2
            G = 11 * (A * A + A * B + B * B - L * D * B) - z * L * D * (
                2 * A + B - L * D
            )
            print(
                f"Run x0={U}/{L}, shift {step}, leaf counts",
                positive(Q),
                positive(J),
                positive(G),
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
