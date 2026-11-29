"""Outward 160-bit dyadic proof on the complete measured edge space, using standard Python."""

from fractions import Fraction as F
from itertools import product
import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BITS = 160
S = 1 << BITS


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        if lo > hi:
            raise ArithmeticError("empty interval")

    @classmethod
    def of(cls, x):
        if isinstance(x, cls):
            return x
        q = F(x) * S
        return cls(q.numerator // q.denominator, -(-q.numerator // q.denominator))

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + -Box.of(y)

    def __rsub__(self, y):
        return Box.of(y) + -self

    def __add__(self, y):
        if not isinstance(y, Box):
            y = Box.of(y)
        return Box(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __mul__(self, y):
        if not isinstance(y, Box):
            y = Box.of(y)
        a, b, c, d = self.lo * y.lo, self.hi * y.lo, self.lo * y.hi, self.hi * y.hi
        return Box(min(a, b, c, d) // S, -(-max(a, b, c, d) // S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = Box.of(y)
        if y.lo <= 0 <= y.hi:
            raise ZeroDivisionError("unresolved interval sign")
        return self * Box(S * S // y.hi, -(-S * S // y.lo))

    def __rtruediv__(self, y):
        return Box.of(y) / self

    def sqrt(self):
        if self.lo < 0:
            raise ArithmeticError("negative squared norm lower bound")
        return Box(isqrt(self.lo * S), 1 + isqrt(self.hi * S))

    def record(self):
        return [str(self.lo), str(self.hi)]

    def decimal(self):
        return [self.lo / S, self.hi / S]


ZERO = Box.of(0)
ONE = Box.of(1)
Z3 = (0, 0, 0)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(a, b, c):
    return dot(a, cross(b, c))


def atanh(x):
    if not 0 <= x.lo <= x.hi < S:
        raise ValueError("log argument")
    ans = ZERO
    term = x
    for j in range(24):
        ans += term / (2 * j + 1)
        term *= x * x
    return ans + Box(0, (term / (49 * (1 - x * x))).hi)


def parameters():
    t = F(1, 3)
    same = (1 + 2 * t * t) / 3
    cross = (1 - t * t) / 3
    lo = 1 / (1 - ((1 - same) / 2) ** 2)
    gains = [(lo / (1 - e) - lo) / 2 for e in (same, cross)]
    rho = F(2, 71)
    u = Box.of(lo + gains[0] * (1 + rho))
    v = Box.of(lo + gains[1])
    g, h = map(Box.of, gains)
    j = atanh(Box.of(rho))
    a = u / 2
    root = (2 * v * v - 3 * a * a).sqrt()
    b = (a + root) / 2
    s = (4 * v * v - u * u).sqrt()
    au = 3 * (s - u * u / s)
    av = 4 * Box.of(3).sqrt() * v + 12 * u * v / s
    vu = 2 * (a * a + b * b) + (4 * b * b + 8 * a * b) * (1 - 3 * a / root) / 4
    vv = (4 * b * b + 8 * a * b) * v / root
    slope = au - av * vu / vv
    eta = 6 * j / (g * slope)
    mu = eta * av / vv
    return a, b, g, h, j, eta, mu, slope


def solve_ldl(m):
    # Symmetric Gaussian elimination. Positive pivots prove positive definiteness.
    a = [list(row) for row in m]
    pivots = []
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot.lo <= 0:
            raise ArithmeticError("Inconclusive positive pivot")
        pivots.append(pivot)
        for i in range(k + 1, len(a)):
            multiplier = a[i][k] / pivot
            for j in range(i, len(a)):
                a[j][i] -= multiplier * a[j][k]
    return pivots


def angular(c):
    v = c["coordinates"]
    edges = [tuple(e) for e in c["edges"]]
    faces = c["faces"]
    match = c["matched"]
    orbits = [set() for _ in edges]
    for shift in range(3):
        for flips in product((-1, 1), repeat=3):
            ids = [
                v.index([flips[j] * p[(j + shift) % 3] for j in range(3)]) for p in v
            ]
            for dest, (i, j) in zip(orbits, edges):
                dest.add(tuple(sorted((ids[i], ids[j]))))
    if not all(
        orbit == {edges[j] for j in range(30) if match[j] == tag}
        for orbit, tag in zip(orbits, match)
    ):
        raise ValueError("Wrong angular orbit")
    matched = [e for e, item in zip(edges, match) if item]
    if sorted(i for e in matched for i in e) != list(range(12)):
        raise ValueError("Native dimers overlap")
    if len({tuple(sorted(f)) for f in faces}) != 20:
        raise ValueError("Faces missing")
    formed = {tuple(sorted((f[i], f[(i + 1) % 3]))) for f in faces for i in range(3)}
    if formed != set(edges):
        raise ValueError("Shape and native seams differ")
    return len(orbits[0])


def verify():
    c = json.loads((HERE / "cell.json").read_bytes())
    if (
        hashlib.sha256((HERE / "SELECTED.md").read_bytes()).hexdigest()
        != c["preparation_sha256"]
    ):
        raise ValueError("Held source not frozen")
    angular(c)
    a, b, g, h, j, eta, mu, slope = parameters()
    axes = {-2: -b, -1: -a, 0: ZERO, 1: a, 2: b}
    p = [tuple(axes[x] for x in v) for v in c["coordinates"]]
    sel = c["columns"]
    n = len(sel)
    metric = [[ZERO] * n for _ in range(n)]
    shape = [[ZERO] * n for _ in range(n)]

    def entries(ids):
        return [(i, divmod(v, 3)) for i, v in enumerate(sel) if v // 3 in ids]

    for edge, match in zip(c["edges"], c["matched"]):
        pair = sub(p[edge[0]], p[edge[1]])
        length = dot(pair, pair).sqrt()
        gain = g if match else h
        derivatives = [
            (i, scale((1 if vert == edge[0] else -1), AXES[ax]))
            for i, (vert, ax) in entries(edge)
        ]
        for i, x in derivatives:
            for k, y in derivatives:
                xx = dot(pair, x) / length
                yy = dot(pair, y) / length
                metric[i][k] += xx * yy / (gain * gain)
                if match:
                    shape[i][k] -= j / (g * length) * (dot(x, y) - xx * yy)
    hull = []
    for face in c["faces"]:
        x, y, z = (p[i] for i in face)
        ba, ca = sub(y, x), sub(z, x)
        w = cross(ba, ca)
        norm = dot(w, w).sqrt()
        unit = scale(1 / norm, w)
        for idx, other in enumerate(p):
            if idx not in face:
                hull.append(dot(w, sub(x, other)))
        ds = []
        for i, (vert, ax) in entries(face):
            dx, dy, dz = [AXES[ax] if v == vert else Z3 for v in face]
            de, df = sub(dy, dx), sub(dz, dx)
            dn = add(cross(de, ca), cross(ba, df))
            ds.append((i, dx, dy, dz, de, df, dn))
        for i, dx, dy, dz, de, df, dn in ds:
            for k, ex, ey, ez, ee, ef, en in ds:
                d2n = add(cross(de, ef), cross(ee, df))
                area = (
                    dot(unit, d2n)
                    + (dot(dn, en) - dot(dn, unit) * dot(en, unit)) / norm
                ) / 2
                vol = (
                    det(dx, ey, z)
                    + det(ex, dy, z)
                    + det(dx, y, ez)
                    + det(ex, y, dz)
                    + det(x, dy, ez)
                    + det(x, ey, dz)
                ) / 6
                shape[i][k] += eta * area - mu * vol
    assert min(t.lo for t in hull) > 0
    alpha = F(3, 8)
    gram = solve_ldl(metric)
    target = [
        [Box.of(alpha) * y - x for x, y in zip(ar, br)] for ar, br in zip(shape, metric)
    ]
    # Both true matrices are symmetric. Store their interval lower triangles as used.
    pds = solve_ldl(target)
    hmin = 1 / (1 + F(2, 71)) ** 2 - alpha
    assert hmin > 0 and slope.lo > 0 and eta.lo > 0 and j.lo > 0
    return {
        "bits": BITS,
        "source": "t=1/3, k=1",
        "ambiguous_positive_pivots": 0,
        "matched_correlation": "2/71",
        "certified_negative_bound_per_squared_edge_mean": str(hmin),
        "geometry_upper_bound_per_squared_edge_mean": str(alpha),
        "lower_metric_ldl_pivots": [str(x.lo) for x in gram],
        "lower_curvature_ldl_pivots": [str(x.lo) for x in pds],
        "convex_facet_gap_lower_dyadic": str(min(x.lo for x in hull)),
        "price_dyadic": eta.record(),
        "volume_multiplier_dyadic": mu.record(),
        "area_split_slope_dyadic": slope.record(),
        "entropy_split_slope_dyadic": (-6 * j / g).record(),
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = verify()
    dest = HERE / "certificate.json"
    if args.write:
        dest.write_text(
            json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
        )
    elif json.loads(dest.read_bytes()) != result:
        raise ValueError("Changed certificate")
    print(
        "60 strictly positive interval pivots; entropy curvature at most",
        -float(F(result["certified_negative_bound_per_squared_edge_mean"])),
        "per squared edge-mean change",
    )
