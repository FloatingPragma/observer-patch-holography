"""Exact coefficient checks for the regular comparison. No simulation input."""

from fractions import Fraction as Q
from itertools import product

from flint import fmpq as R, fmpq_mat, fmpq_poly as Poly


def symbol(x, y):
    # The doubled grid also changes frame by (-1)**(a+b).
    return (
        -x * x - 1 / (x * x) - y * y - 1 / (y * y) + x * x / (y * y) + y * y / (x * x)
    )


def factors():
    c = Poly([0, 1])
    a = Poly([1, -25, -12, 48])
    b = Poly([-11, 16, 1156, -432, -3840, 768, 3072])
    edge = Poly([3, -43, 26, 32])
    return 9 * (c - 1) * a * b, edge**2


def prediction(s):
    f, g = factors()
    poly = f + (s + 3) * g
    l = Poly([0, 1])
    return sum(
        v * (l * l + 1) ** i * l ** (10 - i) * R(1, 1296 * 2**i)
        for i, v in enumerate(poly.coeffs())
    )


def orbit(x, y, coin=None):
    """Two chart halves and a two-dimensional signed translation block.

    Build out of independent input columns. Memory uses two coordinates with
    a third set by zero sum. A static coin has no retained coordinates.
    """
    size = 12 if coin else 20
    matrix = fmpq_mat(size, size)
    for col in range(size):
        for half, channel in product(range(2), repeat=2):
            h = 2 * half + channel
            x0 = [R(int(col == 3 * h + i)) for i in range(3)]
            if coin:
                outgoing = [
                    sum(coin[j] * x0[(i + j) % 3] for j in range(3)) for i in range(3)
                ]
            else:
                w = [R(int(col == 12 + 2 * h + i)) for i in range(2)]
                w.append(-sum(w))
                v = [a - sum(x0) / 3 for a in x0]
                keep = [a + b for a, b in zip(v, w)]
                delta = [a - b for a, b in zip(v, w)]
                turn = delta[1:] + delta[:1]
                outgoing = [sum(x0) / 3 - (a + b) / 2 for a, b in zip(keep, turn)]
                for i in range(2):
                    matrix[12 + 2 * h + i, col] = (keep[i] - turn[i]) / 2
            # X swaps the two components and Y reverses the second sign.
            for i, phase in enumerate((R(1), x, (-1) ** channel * y)):
                other = 2 * (1 - half) + (channel ^ int(i == 1))
                matrix[3 * other + i, col] = outgoing[i] * (
                    phase if half else -1 / phase
                )
    return matrix


def determinant_checks():
    for a, b in product(range(1, 6), repeat=2):
        x, y = R(a), R(b)
        s = symbol(x, y)
        assert orbit(x, y).charpoly() == prediction(s)
        for t in range(-12, 13):
            h = 1 + 3 * t * t
            coin = R(1 - t * t, h), R(2 * t * (t + 1), h), R(2 * t * (t - 1), h)
            u = coin[0]
            assert orbit(x, y, coin).charpoly()(1) == 4 * u * u * (
                (s + 3) * (u - 1) ** 2 + (3 * u + 1) * (u + 3)
            )


def interval(poly, lo, hi):
    lower = upper = R(0)
    for a in reversed(poly.coeffs()):
        ends = [a + b * c for b, c in product((lo, hi), (lower, upper))]
        lower, upper = min(ends), max(ends)
    return lower, upper


def classify(change=Q(0)):
    """Isolate all roots by signs, then bound their dimensionless curvatures."""
    f, g = factors()
    fp = f.derivative()
    assert f.degree() == 10 and f(1) == 0 and 12 * g(1) / fp(1) == R(4, 81)
    # The monic coefficients at -2 and 0 may move by `change`. The
    # polynomial at -3 has twice that uncertainty. Convert to F,G units.
    d = 1296 * R(change.numerator, change.denominator)
    df, dfp, dg = 40 * d, 1540 * d, 20 * d
    assert fp(1) - dfp > 242 * (g(1) + dg)
    assert fp(1) + dfp < 244 * (g(1) - dg)
    out = {}
    for n in (8403, 7937, 6609, 936, 393, -1046, -6297, -7033, -9907):
        a, b = R(n, 10000), R(n + 1, 10000)
        assert f(a) * f(b) < 0
        for _ in range(20):
            mid = (a + b) / 2
            if f(a) * f(mid) < 0:
                b = mid
            else:
                a = mid
        # Enclose all compatible roots in disjoint subintervals.
        a = max(a - R(1, 100000), R(n, 10000))
        b = min(b + R(1, 100000), R(n + 1, 10000))
        assert f(a) * f(b) < 0 and min(abs(f(a)), abs(f(b))) > df
        u, v = interval(fp, a, b)
        w, z = interval(g, a, b)
        u, v, w, z = u - dfp, v + dfp, w - dg, z + dg
        assert w > 0
        if v < 0:
            label = "maximum"
        elif a > 0 and u > 2 * 244 * z:
            label = "below"
        elif b < 0 and 242 * w > v >= u > 0:
            label = "above"
        else:
            raise ValueError("Unresolved curvature")
        out[n] = label
    return out


def coefficients(s):
    return tuple(
        Q(int(v.numerator), int(v.denominator)) for v in prediction(s).coeffs()
    )
