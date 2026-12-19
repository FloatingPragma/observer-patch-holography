"""Rational bounds on L1 centroid chords and a radial Whitney Rayleigh quotient.

The only mesh input is the oriented triangle list. Assume an inscribed
regular parent icosahedron and normalized edge midpoints. All interval
endpoints are Python integers in units of 1/SCALE. No fitted positions,
floating-point eigensolver or assembled mass matrices enter this check.
"""

from dataclasses import dataclass
from itertools import combinations
from math import isqrt

from ...chime import sphere

SCALE = 10**18
WITNESS = (
    (1, 1, 1, 1, 0, -2, -2, 0, 0, 0, 0, 0)
    + (-1, 1, 0, 0, -1, 1, 0, 0, -1, -1, 0, 1, -1, 0, 0)
    + (1, -1, 0, 0, -1, -1, 1, 1, 0, 1, 1, -1, -1, 1, 1)
)


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    def __add__(self, y):
        return Box(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return Box(self.lo - y.hi, self.hi - y.lo)

    def __mul__(self, y):
        if isinstance(y, int):
            a, b = self.lo * y, self.hi * y
            return Box(min(a, b), max(a, b))
        p = [a * b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Box(min(p) // SCALE, -(-max(p) // SCALE))

    def __truediv__(self, y):
        if y.lo <= 0:
            raise ValueError("positive divisor required")
        return self * Box(SCALE**2 // y.hi, -(-(SCALE**2) // y.lo))

    def sqrt(self):
        return Box(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)


ZERO = Box(0, 0)
ONE = Box(SCALE, SCALE)


def gram(faces):
    # The twelve degree-five vertices are the original corners. Every
    # other vertex is incident to exactly two of them.
    neighbors = [set() for _ in WITNESS]
    for face in faces:
        for i, j in combinations(face, 2):
            neighbors[i].add(j)
            neighbors[j].add(i)
    roots = {i for i, row in enumerate(neighbors) if len(row) == 5}
    assert roots == set(range(12))
    labels = [{i} if i in roots else roots & row for i, row in enumerate(neighbors)]
    assert all(len(s) == 2 for s in labels[12:])
    parent = {i: set().union(*(labels[j] for j in neighbors[i])) - {i} for i in roots}
    c = ONE / (ONE * 5).sqrt()

    def axis(i, j):
        if i == j:
            return ONE
        if j in parent[i]:
            return c
        return ZERO - (c if parent[i] & parent[j] else ONE)

    def product(x, y):
        return sum((axis(i, j) for i in x for j in y), ZERO)

    length = [product(s, s).sqrt() for s in labels]

    def dot(i, j):
        return (
            ONE if i == j else product(labels[i], labels[j]) / (length[i] * length[j])
        )

    return dot


def forms(face, dot):
    # G is the 3x3 Gram matrix at the apex. Gradients of the three
    # non-apex barycentric coordinates have Gram G^{-1}.
    i, j, k = face
    a, b, c = dot(j, k), dot(k, i), dot(i, j)
    det = ONE - a * a - b * b - c * c + a * b * c * 2
    adj = (
        (ONE - a * a, a * b - c, a * c - b),
        (a * b - c, ONE - b * b, b * c - a),
        (a * c - b, b * c - a, ONE - c * c),
    )
    r = [WITNESS[h] for h in face]
    # u = -grad lambda_0 and v = sum r_i grad lambda_i. The field is
    # lambda_0 v + (sum r_i lambda_i) u. Its curl is -2 u cross v.
    rows = [sum(row, ZERO) for row in adj]
    uu = sum(rows, ZERO) / det
    uv = sum((rows[t] * r[t] for t in range(3)), ZERO) / det
    vv = sum((adj[t][s] * r[t] * r[s] for t in range(3) for s in range(3)), ZERO) / det
    # Integrate the squared curl and squared field. The common volume
    # factor 1/6 cancels. Integral lambda_i lambda_j / V = (1 + delta_ij)/20.
    root = det.sqrt()
    top = root * (uu * vv - uv * uv) * 4
    bottom = (
        root
        * (vv * 2 + uv * (2 * sum(r)) + uu * (sum(x * x for x in r) + sum(r) ** 2))
        / (ONE * 20)
    )
    return top, bottom


def verify():
    faces = sphere.sphere(1).tolist()
    dot = gram(faces)
    top, bottom = ZERO, ZERO
    opposite = {}
    for face in faces:
        a, b = forms(face, dot)
        top, bottom = top + a, bottom + b
        for i in face:
            opposite.setdefault(tuple(sorted(set(face) - {i})), []).append(i)
    assert len(opposite) == 120
    # The two shared vertices cancel in the difference of face centroids.
    chords = [((ONE - dot(i, j)) * 2).sqrt() / (ONE * 3) for i, j in opposite.values()]
    shortest = Box(min(x.lo for x in chords), min(x.hi for x in chords))
    ratio = top / bottom
    if shortest.lo * 1000 <= 324 * SCALE or ratio.lo <= 39 * SCALE:
        raise ArithmeticError("bounds too weak")
    return shortest, ratio


if __name__ == "__main__":
    chord, rayleigh = verify()
    print("Denominator", SCALE, "centroid chord", chord, "Rayleigh quotient", rayleigh)
