"""Exact interval certificates for the six delivered records around loop 420."""

import json
from fractions import Fraction as F
from math import lcm
from functools import cache
from itertools import combinations, product
from pathlib import Path
from . import pair, cores, winding as w

loop = (101, 103, 102, 108, 111, 109)
RECORD = Path(__file__).resolve().parents[1] / "records" / "loop420.json"


def tables():
    raw = json.loads(RECORD.read_text())["commands"]
    return {
        int(v): {int(i): tuple(tuple(z) for z in cmd) for i, cmd in row.items()}
        for v, row in raw.items()
    }


def fold(row):
    return {
        i: tuple(x[j] - x[w.OPP[j]] for x in cmd for j in w.AXES)
        for i, cmd in row.items()
    }


V = dict(zip(loop, ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)), strict=True))


def side(a, b, p):
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def clip(t, u):
    points = [V[i] for i in t]
    for i, j in w.edges(u):
        a, b = V[i], V[j]
        new = []
        for x, y in w.edges(points):
            h, k = side(a, b, x), side(a, b, y)
            if h >= 0:
                new.append(x)
            if h * k < 0:
                new.append(
                    tuple(F(h * v - k * r, h - k) for r, v in zip(x, y, strict=True))
                )
        points = new
    for i in range(1, len(points) - 1):
        tri = (points[0], points[i], points[i + 1])
        if side(*tri) > 0:
            yield tri


@cache
def weights(t, x):
    den = side(*(V[i] for i in t))
    a = tuple(F(side(V[i], V[j], x), den) for i, j in w.edges(t))
    assert min(a) >= 0 and sum(a) == 1
    return (a[1], a[2], a[0])


def interpolate(tri, t, u, a, b):
    d = lcm(
        *(factor.denominator for v in (t, u) for x in tri for factor in weights(v, x))
    )

    def plane(row, v):
        return tuple(
            tuple(
                sum(
                    int(l * d) * row[h][k]
                    for h, l in zip(v, weights(v, x), strict=True)
                )
                for k in range(12)
            )
            for x in tri
        )

    return plane(a, t), plane(b, u)


def triangulations(polygon):
    if len(polygon) == 2:
        yield ()
        return
    for i in range(1, len(polygon) - 1):
        for left, right in product(
            triangulations(polygon[: i + 1]), triangulations(polygon[i:])
        ):
            yield ((polygon[0], polygon[i], polygon[-1]),) + left + right


@cache
def overlay():
    choices = tuple(combinations(loop, 3))
    parts = {(t, u): tuple(clip(t, u)) for t, u in product(choices, repeat=2)}
    area = {key: sum(side(*tri) for tri in pieces) for key, pieces in parts.items()}
    fans = tuple(triangulations(loop))
    assert len(set(fans)) == 14
    for a, b in product(fans, repeat=2):
        assert sum(area[t, u] for t in a for u in b) == 12
    return tuple((t, u, tri) for (t, u), parts_ in parts.items() for tri in parts_)


def overlays(a, b):
    leaves = 0
    for t, u, tri in overlay():
        p, q = interpolate(tri, t, u, a, b)
        leaves += w.regular(p, q, -1)
    return leaves


def certify(corners, depth):
    nodes = tuple(set(x for row in corners for x in row))
    if w.clear([w.form(x, y) for i, x in enumerate(nodes) for y in nodes[i:]]):
        return 1
    # For fixed argument x the determinant is multi-affine in p,q,r.
    for p, q, r in corners:
        du, dv = w.sub(q, p), w.sub(r, p)
        u = [w.form(x, du) for x in nodes]
        v = [w.form(x, dv) for x in nodes]
        if not all(w.sign(*w.det(a, b)) == -1 for a in u for b in v):
            break
    else:
        return 1
    if not depth:
        raise w.Unresolved("skew")
    return sum(
        certify(child, depth - 1)
        for child in zip(*(w.patches(row) for row in corners), strict=True)
    )


def stagger(a, b, t, lo, hi, n):
    v = max(lo - 1, 0)

    def mix(i, k):
        return w.add(w.scale(a[i], n - k), w.scale(b[i], k))

    corners = list(product(*[(mix(i, v), mix(i, hi)) for i in t]))
    try:
        return certify(corners, 2 if hi - lo > 1 else 6)
    except w.Unresolved:
        if hi - lo <= 1:
            raise
        mid = (hi + lo) // 2
        return stagger(a, b, t, lo, mid, n) + stagger(a, b, t, mid, hi, n)


def certify_step(version):
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    n = {7: 32, 8: 128, 9: 8}[version]
    data = tables()
    before, after = data[version], data[version + 1]
    # Check all boundary mixtures, including unsynchronized ones.
    for i, j in w.edges(loop):
        assert pair.clear_hull(tuple(row[h] for row in (before, after) for h in (i, j)))
    a, b = fold(before), fold(after)
    assert (
        w.degree(tuple(a[i] for i in loop)) == w.degree(tuple(b[i] for i in loop)) == -1
    )
    assert w.walls(loop, a, b) == [0] * 6
    alternate = []
    for mask in range(64):
        counts = cores.possible_counts(
            [(after if mask >> j & 1 else before)[i] for j, i in enumerate(loop)]
        )
        if counts != {(0, 1)}:
            assert counts == {(0, 1), (1, 2)}
            alternate.append(mask)
    leaves = [stagger(a, b, t, 0, n, n) for t in combinations(loop, 3)]
    return dict(
        common=overlays(a, b), denominator=n, staggered=leaves, alternatives=alternate
    )


def region(points, coords, steps=12):
    # Every certified triangle contains at most one negative zero.
    count = w.zeros(points)
    if count == (0, 0):
        return None
    assert count == (0, 1)
    if steps == 0:
        return coords
    children = [
        region(p, c, steps - 1)
        for p, c in zip(w.patches(points), w.patches(coords), strict=True)
    ]
    (child,) = (x for x in children if x is not None)
    return child


def enclosures(row):
    boxes = {}
    for t in combinations(loop, 3):
        triangle = region(tuple(row[h] for h in t), tuple(V[h] for h in t))
        if triangle is not None:
            boxes[t] = tuple((min(z), max(z)) for z in zip(*triangle, strict=True))
    for fan in triangulations(loop):
        assert len(set(fan) & boxes.keys()) == 1
    return list(boxes.values())


def separation(a, b):
    # Chart (x/2,sqrt(3)y/2) has unit side. Denominator 2^13.
    def gap(left, right):
        return max(left[0] - right[1], right[0] - left[1], 0)

    def square(p, q):
        return gap(p[0], q[0]) ** 2 + 3 * gap(p[1], q[1]) ** 2

    return min(square(x, y) for x, y in product(a, b))


def locations():
    data = tables()
    boxes = [enclosures(fold(data[v])) for v in range(7, 11)]
    margins = [separation(x, y) for x, y in combinations(boxes, 2)]
    right = min(q[0][0] - p[0][1] for p, q in product(boxes[1], boxes[2]))
    assert min(margins) > 0 and right > 0
    return dict(squared=margins, horizontal=right)


if __name__ == "__main__":
    print(
        json.dumps(
            {"steps": {v: certify_step(v) for v in (7, 8, 9)}, "locations": locations()}
        )
    )
