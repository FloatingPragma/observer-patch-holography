"""An integer reader of two signed command sums, with no simulator input."""

from functools import lru_cache
from itertools import combinations

from .readings import NEAR, OPP

AXES = tuple(i for i, j in enumerate(OPP) if i < j)
COEFFICIENTS = tuple(
    tuple((1 if j in NEAR[i] else -1) if i != j else 0 for j in AXES) for i in AXES
)
LOOPS = ((0, 1, 3, 4, 2), (0, 2, 8, 9, 5))
PATCH = sorted(set().union(*LOOPS))


def commands(pages):
    x, y = [0] * 12, [0] * 12
    for a, q, b, w in pages:
        if a * b != w or abs(a) != 1 or abs(b) != 1:
            raise ValueError("Invalid signs")
        x[q] += a
        y[q] += b
    return tuple(v[i] - v[OPP[i]] for v in (x, y) for i in AXES)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def scale(x, k):
    return tuple(k * a for a in x)


# Each coefficient pair represents a+b*sqrt(5).
def sign(a, b):
    v = a if a * a > 5 * b * b else b
    return (v > 0) - (v < 0)


@lru_cache(maxsize=16384)
def off(x):
    return tuple(
        sum(a * b for a, b in zip(row, x, strict=True)) for row in COEFFICIENTS
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


@lru_cache(maxsize=65536)
def form(p, q):
    a, b = p[:6], p[6:]
    x, y = q[:6], q[6:]
    u, v = off(x), off(y)
    return (
        dot(a, u) - dot(b, v),
        dot(a, x) - dot(b, y),
        dot(a, v) + dot(b, u),
        dot(a, y) + dot(b, x),
    )


def det(a, b):
    x, y, u, v = a
    j, k, l, m = b
    return x * l + 5 * y * m - u * j - 5 * v * k, x * m + y * l - u * k - v * j


def clear(values):
    for i in (0, 2):
        if abs(sum(sign(z[i], z[i + 1]) for z in values)) == len(values):
            return True
    return False


def multiply(a, b):
    x, y = a
    u, v = b
    return x * u + 5 * y * v, x * v + u * y


def hits(a, b, c):
    """Does a + 2tb + t^2 c vanish for t in [0,infinity], including c=0?"""
    if not any(a) or not any(c):
        return True
    bc = det(b, c)
    ac = det(a, c)
    if any(bc):
        return sign(*ac) * sign(*bc) < 0 and multiply(ac, ac) == scale(
            multiply(bc, det(a, b)), 4
        )
    if any(ac):
        return False
    i = 0 if any(a[:2]) else 2
    u, v, z = (row[i : i + 2] for row in (a, b, c))
    if sign(*u) != sign(*z):
        return True
    return sign(*u) * sign(*v) < 0 and sign(*sub(multiply(v, v), multiply(u, z))) >= 0


class ContourZero(ValueError):
    """A transmitted contour passes through the detector origin."""


class Unresolved(ValueError):
    """The detector may vanish on the contour or inside a critical region."""


def arc(a, b, c, depth):
    # Bernstein coefficients of the observed quadratic on a contact.
    if clear((a, b, c)):
        if sign(*a[:2]) > 0:
            return int(sign(*c[2:]) > 0) - int(sign(*a[2:]) > 0)
        return 0
    if not depth:
        raise Unresolved("Arc")
    left, right = add(a, b), add(b, c)
    middle = add(left, right)
    return arc(scale(a, 4), scale(left, 2), middle, depth - 1) + arc(
        middle, scale(right, 2), scale(c, 4), depth - 1
    )


@lru_cache(maxsize=32768)
def count(p, q):
    a, b, c = form(p, p), form(p, q), form(q, q)
    if hits(a, b, c):
        raise ContourZero
    return arc(a, b, c, 22)


def edges(loop):
    return zip(loop, loop[1:] + loop[:1], strict=True)


def degree(nodes):
    return sum(count(p, q) for p, q in edges(nodes))


def walls(loop, before, after):
    return [degree((before[i], before[j], after[j], after[i])) for i, j in edges(loop)]


def faces(neighbours):
    unseen = {(i, j) for i, row in enumerate(neighbours) for j in row}
    result = []
    while unseen:
        start = min(unseen)
        i, j = start
        cycle = []
        while True:
            unseen.remove((i, j))
            cycle.append(i)
            row = neighbours[j]
            i, j = j, row[(row.index(i) + 1) % 3]
            if (i, j) == start:
                break
        if len(set(cycle)) != len(cycle) or len(cycle) not in (5, 6):
            raise ValueError("Unexpected corner")
        result.append(tuple(cycle))
    if 2 * len(result) != 4 + len(neighbours):
        raise ValueError("Surface count")
    return result


def patches(triangle):
    a, b, c = triangle
    u, v, w = add(a, b), add(b, c), add(c, a)
    return ((scale(a, 2), u, w), (u, scale(b, 2), v), (w, v, scale(c, 2)), (u, v, w))


def orientation(a, b):
    # Bound the value and both columns of the spatial derivative on
    # a triangular prism. Include all cross terms between the two times.
    nodes = a if a == b else a + b
    if clear([form(x, y) for i, x in enumerate(nodes) for y in nodes[i:]]):
        return 0
    sides = (a,) if a == b else (a, b)
    u = [form(x, sub(q, p)) for p, q, _ in sides for x in nodes]
    v = [form(x, sub(r, p)) for p, _, r in sides for x in nodes]
    s = sign(*det(u[0], v[0]))
    if s and all(sign(*det(x, y)) == s for x in u for y in v):
        return s
    return None


@lru_cache(maxsize=16384)
def zeros(triangle, depth=16):
    s = orientation(triangle, triangle)
    if s == 0:
        return 0, 0
    if s:
        n = degree(triangle)
        if n * s < 0:
            raise ValueError("Wrong orientation")
        return max(n, 0), max(-n, 0)
    if not depth:
        raise Unresolved("Critical triangle")
    return tuple(
        map(sum, zip(*(zeros(t, depth - 1) for t in patches(triangle)), strict=True))
    )


def fans(nodes):
    # All five triangulations of a pentagon.
    if len(nodes) != 5:
        raise ValueError("Pentagon required")
    pts = nodes + nodes
    return [
        tuple(
            map(
                sum,
                zip(
                    *(zeros((pts[i], pts[i + j], pts[i + j + 1])) for j in (1, 2, 3)),
                    strict=True
                ),
            )
        )
        for i in range(5)
    ]


def regular(a, b, expected, depth=24):
    s = orientation(a, b)
    if s == 0 or s == expected:
        return 1
    if not depth:
        raise Unresolved("Prism")
    if depth % 2:
        mid = tuple(add(x, y) for x, y in zip(a, b, strict=True))
        return regular(
            tuple(scale(x, 2) for x in a), mid, expected, depth - 1
        ) + regular(mid, tuple(scale(x, 2) for x in b), expected, depth - 1)
    return sum(
        regular(x, y, expected, depth - 1)
        for x, y in zip(patches(a), patches(b), strict=True)
    )


def boundary(a, b, depth=14):
    # Bilinear mixtures on one contact. Subdivide both parameters.
    nodes = a + b
    if clear([form(x, y) for i, x in enumerate(nodes) for y in nodes[i:]]):
        return 1
    if not depth:
        raise Unresolved("Boundary")
    p, q = a
    r, s = b
    # Exchange the roles of the parameters after each bisection.
    mid = add(p, q), add(r, s)
    return boundary((scale(p, 2), scale(r, 2)), mid, depth - 1) + boundary(
        mid, (scale(q, 2), scale(s, 2)), depth - 1
    )


def track(loop, before, after, expected, *, omit=None):
    def take(row, subset):
        return tuple(row[h] for h in subset)

    total = sum(boundary(take(before, e), take(after, e)) for e in edges(loop))
    triangles = [
        regular(take(before, t), take(after, t), expected)
        for t in combinations(loop, 3)
        if t != omit
    ]
    return total, triangles
