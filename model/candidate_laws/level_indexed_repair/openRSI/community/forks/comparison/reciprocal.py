"""Exclude fixed incoming bearings under reciprocal transfer, from marks alone."""

from itertools import combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SEVEN = run_path(str(HERE / "seven.py"))
P = 10007


def survey(count, j, k):
    # Scaled angular inputs, using only a local table of seven inclusion rates.
    i = 1

    def p(*cols):
        return count[sum(1 << x for x in cols)]

    def sq(a, b):
        return 1 - p(a, b) / (p(a) * p(b))

    a2, b2, c2 = sq(i, j), sq(i, k), sq(j, k)
    assert all(0 < x < 1 for x in (a2, b2, c2))
    d2 = p(i, j, k) / (p(i) * p(j) * p(k))
    abc = (d2 - 1 + a2 + b2 + c2) / 2
    assert d2 > 0 and abc > 0 and abc**2 == a2 * b2 * c2
    return a2, b2, d2, abc / (a2 * b2)


def prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n) + 1))


def binary_rank(values):
    # Each odd-prime row kills every rational square class. Full column rank
    # certifies that no nonempty subproduct of the entries is a rational square.
    nums = [x.numerator * x.denominator for x in values]
    excluded = prod(nums)
    basis = {}
    for p in range(79, 2000, 2):
        if not prime(p) or excluded % p == 0:
            continue
        squares = {k * k % p for k in range(1, p)}
        row = sum(1 << j for j, n in enumerate(nums) if n % p not in squares)
        while row:
            k = row.bit_length() - 1
            if k not in basis:
                basis[k] = row
                break
            row ^= basis[k]
        if len(basis) == len(values):
            break
    return len(basis)


def mul(x, y):
    # P is 3 mod 4. Adjoin a square root of -1 for the certificate.
    return (x[0] * y[0] - x[1] * y[1]) % P, (x[1] * y[0] + x[0] * y[1]) % P


def root(x):
    z = pow(x, (P + 1) // 4, P)
    y = (z, 0) if z * z % P == x else (0, z)
    assert mul(y, y) == (x, 0)
    return y


def coefficients(data):
    # Every denominator is a unit. The fifth coefficient is scaled R^2.
    a2, b2, d2, f = (x.numerator * pow(x.denominator, -1, P) % P for x in data)
    a, b, d = map(root, (a2, b2, d2))
    ab = mul(a, b)
    c = mul(ab, (f, 0))

    def part(i):
        unit = 1 - i
        z = unit - c[i]
        return (
            2 * z,
            -2 * (z + a[i] - b[i]),
            -2 * d[i],
            unit + a[i] - b[i] - ab[i],
            unit - a[i] - b[i] + ab[i],
        )

    return tuple(zip(part(0), part(1), strict=True))


def matrix(panels):
    # Multiply each bilinear equation by every cubic monomial in the left
    # coordinates. Sort the quartic on that side and keep the right label.
    def monomials(n):
        return combinations_with_replacement(range(4), n)

    basis = {z: i for i, z in enumerate(monomials(4))}
    mat = []
    for left, right in panels:
        x, y = coefficients(left), coefficients(right)
        for mon in monomials(3):
            a, b = [0] * 140, [0] * 140
            for i, j in product(range(4), repeat=2):
                k = 4 * basis[tuple(sorted((*mon, i)))] + j
                u, v = mul(x[i], y[j])
                if i == j == 3:
                    r, s = mul(x[4], y[4])
                    u -= r
                    v -= s
                a[k] = u % P
                b[k] = v % P
            # Real and imaginary components of a row and its multiple by i.
            mat.extend([a + b, [(-x) % P for x in b] + a])
    assert len(mat) == 280 and all(len(r) == 280 for r in mat)
    return mat


def rank(mat):
    n = 0
    for i in range(len(mat[0])):
        j = next((j for j in range(n, len(mat)) if mat[j][i]), None)
        if j is None:
            continue
        a = pow(mat[j][i], -1, P)
        mat[n], mat[j] = mat[j], mat[n]
        top = [a * x % P for x in mat[n][i:]]
        for k in range(n + 1, len(mat)):
            b = mat[k][i]
            if b:
                mat[k][i:] = [
                    (x - b * y) % P for x, y in zip(mat[k][i:], top, strict=True)
                ]
        n += 1
    return n


def check(data=None):
    if data is None:
        data = SEVEN["check"]()
    assert prime(P) and P % 4 == 3
    panels = [(survey(count, 0, 2), survey(count, 3, 4)) for _, _, count in data]
    rad = [x for panel in panels for block in panel for x in block[:3]]
    assert len(rad) == binary_rank(rad) == 42
    size = rank(matrix(panels))
    assert size == 280
    # A copy of the sixth survey cannot supply the seventh constraint.
    reduced = rank(matrix(panels[:6] + panels[5:6]))
    assert reduced == 240
    print("42 independent square classes, ranks", size, reduced)
    return size


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
