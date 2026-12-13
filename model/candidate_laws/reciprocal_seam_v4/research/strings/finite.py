"""Exact sign and translation comparisons for two finite string preparations."""

from fractions import Fraction as F
from math import comb, isqrt, pi, sin, sqrt
import json

UNIT = 1 << 20
CASES = ((3, 34), (9, 96))
ONE = (1, 0)
ZERO = (0, 0)


def point(z):
    return round(UNIT * z.real), round(UNIT * z.imag)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def square(z):
    return z[0] ** 2 + z[1] ** 2


def tables(n, size):
    """Weights per site, indexed by the count of occupied sites to the left."""
    t = (1 + sqrt(n * n + 1)) / 2
    h = -n / 2 + 1j * t
    r = (h + n - 1j) / (h + n)
    weights = []
    for x in range(size):
        row = []
        for j in range(n + 1):
            base = h if x % 2 else h - 1j
            empty = point((base + j) / (base + n))
            tag = ZERO
            if j < n and j <= x <= size - n + j:
                taper = sin(pi * (x - j + 1) / (size - n + 2)) ** (
                    0.5 if j in (0, n - 1) else 0.125
                )
                tag = point(taper * (r if x % 2 else 1))
            row.append((empty, tag))
        weights.append(row)
    return weights


def norms(w, n):
    """Sum squared prefix and suffix amplitudes conditional on the cut count."""
    left = [[1] + [0] * n]
    right = [[0] * n + [1]]
    for row in w:
        left.append(
            [
                left[-1][j] * square(row[j][0])
                + (left[-1][j - 1] * square(row[j - 1][1]) if j else 0)
                for j in range(n + 1)
            ]
        )
    for row in reversed(w):
        right.append(
            [
                right[-1][j] * square(row[j][0])
                + (right[-1][j + 1] * square(row[j][1]) if j < n else 0)
                for j in range(n + 1)
            ]
        )
    assert left[-1][n] == right[-1][0] > 0
    return left, right[::-1]


def translation(w, n, shift=2):
    """Real overlap with a shifted copy. Every unmatched site must be empty."""
    cols = [ONE] + [ZERO] * n

    def weight(x, j, b):
        return w[x][j][b] if 0 <= x < len(w) else (ZERO if b else ONE)

    for x in range(len(w) + shift):
        target = [ZERO] * (n + 1)
        for j, z in enumerate(cols):
            for b in range(min(1, n - j) + 1):
                a, d = weight(x, j, b)
                u, v = mul(mul(z, (a, -d)), weight(x - shift, j, b))
                e, f = target[j + b]
                target[j + b] = (e + u, f + v)
        cols = target
    return cols[-1][0]


def sign_price(w, n, left, right):
    """Numerator of 4<Q>. Reflect odd triples before reading either sign."""
    edge = [(ONE, ZERO)] * (n + 1)
    rows = [edge, edge, *w, edge, edge]
    total = 0
    for x in range(-2, len(w)):
        for j, prefix in enumerate(left[max(x, 0)]):
            if not prefix:
                continue
            for count in (1, 2):
                if j + count > n:
                    continue
                suffix = right[min(x + 3, len(w))][j + count]
                if not suffix:
                    continue
                # Each of three configurations is named by its minority site.
                amps = []
                for lone in range(3):
                    z = ONE
                    k = j
                    for d in range(3):
                        bit = int((lone == d) == (count == 1))
                        z = mul(z, rows[x + 2 + d][k][bit])
                        k += bit
                    amps.append(z)
                a, b, c = amps[::-1] if x % 2 else amps
                ar, ai = a
                br, bi = b
                cr, ci = c
                first = square((ar - br, ai - bi))
                second = square(
                    (ar - ai + br + bi - 2 * cr, ar + ai + bi - br - 2 * ci)
                )
                total += prefix * suffix * (2 * first + second)
    return total


def readings(w, n):
    left, right = norms(w, n)
    total = left[-1][n]
    q = F(sign_price(w, n, left, right), 4 * total)
    return q, F(translation(w, n), total), F(translation(w, n, 4), total)


def root_upper(x):
    scale = 10**12
    return F(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)


def split_lower(n, z):
    y = 1 - root_upper((1 + z) / 2)
    return 8 * y / (n + root_upper(n * n - 2 * (n - 1) * y))


def run(n, size):
    q, z, z4 = readings(tables(n, size), n)
    floor = split_lower(n, z)
    if not q < floor:
        raise ArithmeticError("No strict separation")
    return dict(
        tags=n,
        sites=size,
        patterns=comb(size, n),
        price=float(q),
        translation=float(z),
        translation_four=float(z4),
        split_floor=float(floor),
        margin=float(floor - q),
    )


if __name__ == "__main__":
    print(json.dumps([run(*case) for case in CASES], indent=2))
