"""Certified propagation of thirty independent clock-length error bars to material volume."""

from fractions import Fraction as F
from certificate import Box, S, cross, det, dot, sub


def inv(matrix):
    n = len(matrix)
    ar = [list(a) + [float(j == i) for j in range(n)] for i, a in enumerate(matrix)]
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(ar[j][i]))
        ar[i], ar[k] = ar[k], ar[i]
        row = [v / ar[i][i] for v in ar[i]]
        ar[i] = row
        for j in range(n):
            if j != i:
                factor = ar[j][i]
                ar[j] = [v - factor * x for v, x in zip(ar[j], row)]
    return [a[n:] for a in ar]


def jac(c, p):
    edges = c["edges"]
    cols = c["columns"]
    d = []
    for i, j in edges:
        v = sub(p[i], p[j])
        d.append([2 * v[k % 3] * (int(k // 3 == i) - int(k // 3 == j)) for k in cols])
    return d


def sqdist(p, c):
    return [dot(v, v) for i, j in c["edges"] for v in (sub(p[i], p[j]),)]


def upper(t):
    return Box(0, max(-t.lo, t.hi))


def enclosure(c, points, lens, length_error):
    # Rounded centers and approximate inverse serve as rational candidates. The
    # error bounds depend only on verified dyadic identities at those candidates.
    cols = c["columns"]
    p = [list(row) for row in points]
    rad = F(1, 300000)
    assert rad > length_error
    for _ in range(3):
        B = inv(jac(c, p))
        dy = [v * v - x for v, x in zip(lens, sqdist(p, c))]
        for k, row in zip(cols, B):
            p[k // 3][k % 3] += dot(row, dy)
    B = [[Box.of(F(x)) for x in row] for row in inv(jac(c, p))]
    p = [[Box.of(F(v)) for v in row] for row in p]
    lens = [Box.of(F(v)) for v in lens]
    J = jac(c, p)
    lensq = sqdist(p, c)
    normB = Box(0, max(sum(upper(v).hi for v in row) for row in B))
    residual = Box(0, max(upper(box - v * v).hi for box, v in zip(lensq, lens)))
    scale = Box(0, max(v.hi for v in lens))
    rhs = residual + Box.of(rad) * (2 * scale + Box.of(rad))
    BJ = list(zip(*J))
    err = Box(
        0,
        max(
            sum(
                upper(Box.of(int(i == j)) - dot(row, col)).hi
                for j, col in enumerate(BJ)
            )
            for i, row in enumerate(B)
        ),
    )
    # For ||z||_infty<=r, the squared-length remainder is at most 12*r^2
    # and its Lipschitz bound is 24*r. The ball maps strictly into itself.
    r = Box(0, (normB * rhs * 2).hi)
    assert err.hi < S // 10**9 and (normB * (rhs + 12 * r * r) + err * r).hi < r.hi
    assert (err + 24 * normB * r).hi < S
    volume = Box.of(0)
    grads = [[Box.of(0) for _ in range(3)] for _ in range(12)]
    for i, j, k in c["faces"]:
        volume += det(p[i], p[j], p[k]) / 6
        for a, b, v in ((j, k, i), (k, i, j), (i, j, k)):
            xyz = cross(p[a], p[b])
            for axis, s in enumerate(xyz):
                grads[v][axis] += s / 6
    g = [grads[k // 3][k % 3] for k in cols]
    gsize = sum(upper(v) for v in g)
    adjoint_size = sum(upper(dot(g, b)) for b in zip(*B))
    M = Box(0, max(upper(x).hi for row in p for x in row))
    delta = (
        adjoint_size * (rhs + 12 * r * r)
        + gsize * err * r
        + len(c["faces"]) * r * r * (3 * M + r)
    )
    return {
        "estimate": (volume.lo + volume.hi) / (2 * S),
        "interval": [(volume.lo - delta.hi) / S, (volume.hi + delta.hi) / S],
        "length_half_width": float(rad),
        "max_coordinate_radius": r.hi / S,
        "max_inverse_residual": err.hi / S,
    }
