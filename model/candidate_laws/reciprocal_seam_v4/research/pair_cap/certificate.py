"""Exact rational witnesses for tie-only preparation on a short line."""

from itertools import combinations

from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ, QQ_I

from ..pair_band.projection import X, ZZ_I, junit, _residue


def matrix(rows):
    return DomainMatrix(rows, (len(rows), len(rows[0])), QQ_I)


def adjoint(m):
    return matrix([[QQ_I(x.x, -x.y) for x in row] for row in m.transpose().to_list()])


def factors(words, tail=0):
    """U,H with U H U* the compression of the integrated band comparison."""
    q = max(y // 2 for x, y in words)
    k = 2 * q + 1
    b, c = X + 1, X + 1 - junit
    rows = []
    for x, y in words:
        j, p = divmod(x, 2)
        m, r = divmod(y - x - 1, 2)
        poly = ((b - 2) * (c - 2)) ** j * (X * (X - junit)) ** m * (c - 2) ** p
        poly *= (X - p * junit) ** r
        poly *= b ** (q - j - m - p * r) * c ** (q - j - m - p - (1 - p) * r)
        assert poly.degree() < k
        rows.append([QQ_I.convert(poly.get((i,), ZZ_I.zero)) for i in range(k)])
    poles = {ZZ_I(a, j): q + tail + 1 for a in (-1, 1) for j in (0, 1)}
    moments = []
    for i in range(2 * k - 1):
        poly = X**i * (X * (X - junit)) ** (2 * tail)
        moments.append(2 * sum(_residue(poly, z, poles) for z in poles if z.x == -1))
    h = matrix([[(-1) ** j * moments[i + j] for j in range(k)] for i in range(k)])
    return matrix(rows), h


def positive(h):
    """Sylvester's criterion in Gaussian rationals."""
    if (h - adjoint(h)).is_zero_matrix is False:
        return False
    for i in range(1, h.shape[0] + 1):
        det = h[:i, :i].det()
        if det.y or det.x <= 0:
            return False
    return True


def certificate(origin):
    """Certify strict p < 87/100, for either release parity."""
    if origin not in (0, 1):
        raise ValueError("Expected a parity")
    seats = range(origin, origin + 12)
    words = list(combinations(seats, 2))
    n, d = len(seats), len(words)
    u, h = factors(words)
    b = matrix([[QQ_I(int(j in pair)) for j in seats] for pair in words])
    v = b.transpose() * u
    s = matrix([[QQ_I.one] * d]) * u
    # Compress the projectors on the constant, site and remaining sectors.
    a0 = (adjoint(s) * s) / d
    a1 = (adjoint(v) * v - 2 * (n - 1) * a0) / (n - 2)
    a2 = adjoint(u) * u - a0 - a1
    a, b = QQ(846, 1000), QQ(714, 1000)
    t = QQ(87, 100) + a / d + 2 * b / n
    assert t > a > b > 0
    g = a0 / (t - a) + a1 / (t - b) + a2 / t
    return positive(h) and positive(h - h * g * h)


if __name__ == "__main__":
    for origin in (0, 1):
        if not certificate(origin):
            raise ArithmeticError("Inconclusive witness")
        print(f"Release parity {origin} verified p < 87/100")
