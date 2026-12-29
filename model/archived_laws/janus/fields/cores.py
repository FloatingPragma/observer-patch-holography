"""Count individual simple zeros on a Janus contour with affine command triangles."""

from functools import lru_cache
from itertools import combinations_with_replacement

from .pair import crossing, plus, polar, separated, sign


def difference(a, b):
    return tuple(tuple(x - y for x, y in zip(u, v)) for u, v in zip(a, b))


def determinant(u, v):
    """det(u,v) in the basis 1, sqrt(5)."""
    (x, a), (y, b) = u
    (s, c), (t, d) = v
    return x * t - y * s + 5 * (a * d - b * c), x * d + a * t - y * c - b * s


def triangle(p, q, r, depth=14):
    """Positive and negative simple zeros. Fail closed on an unresolved leaf."""
    nodes = (p, q, r)
    if separated(nodes):
        return 0, 0
    if any(not any(map(sign, polar(v, v))) for v in nodes):
        raise ValueError("Detector zero at a subdivision vertex")
    # The derivative along direction d is twice the polar form with d.
    # Check the six quadratic Bernstein coefficients of the Jacobian.
    du, dv = difference(q, p), difference(r, p)
    u = [polar(v, du) for v in nodes]
    v = [polar(w, dv) for w in nodes]
    signs = set()
    for i, j in combinations_with_replacement(range(3), 2):
        a, b = determinant(u[i], v[j])
        c, d = determinant(u[j], v[i])
        signs.add(sign((a + c, b + d)))
    if signs in ({1}, {-1}):
        degree = crossing(p, q) + crossing(q, r) + crossing(r, p)
        assert degree == 0 or sign((degree, 0)) in signs
        return max(degree, 0), max(-degree, 0)
    if depth == 0:
        raise ValueError("Unresolved Jacobian sign near a possible zero")
    # Clear the midpoint denominators by doubling every command.
    x, y, z = plus(p, q), plus(q, r), plus(r, p)
    children = ((plus(p, p), x, z), (x, plus(q, q), y), (z, y, plus(r, r)), (x, y, z))
    counts = [triangle(*child, depth - 1) for child in children]
    return tuple(map(sum, zip(*counts)))


def possible_counts(points):
    """All signed counts over convex polygon triangulations with no new vertices."""
    @lru_cache(None)
    def split(i, j):
        if j == i + 1:
            return {(0, 0)}
        totals = set()
        for k in range(i + 1, j):
            a, b = triangle(points[i], points[k], points[j])
            for left, right in split(i, k):
                for u, v in split(k, j):
                    totals.add((a + left + u, b + right + v))
        return totals

    if len(points) < 3:
        raise ValueError("A polygon needs at least three vertices")
    return split(0, len(points) - 1)
