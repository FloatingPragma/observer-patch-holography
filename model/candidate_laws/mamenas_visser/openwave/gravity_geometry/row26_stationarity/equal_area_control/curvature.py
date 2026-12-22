"""Intrinsic integrated mean curvature, conjugate shape coordinates and parallel offsets."""

import math
from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parent.parent / "proper_ball"))
from material import cap_vertices, geometry


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def det(a, b, c):
    return dot(a, cross(b, c))


def curvature(length):
    vertices = cap_vertices(*length)
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces.extend([(10, i, j), (11, 5 + i, 5 + j), (i, j, 5 + i), (5 + i, 5 + j, j)])
    edges = {}
    for face in faces:
        a, b, c = [vertices[i] for i in face]
        n = cross(
            [y - x for y, x in zip(b, a, strict=True)],
            [y - x for y, x in zip(c, a, strict=True)],
        )
        norm = math.copysign(math.hypot(*n), dot(n, a))
        n = [v / norm for v in n]
        for i, j in zip(face, (face[1], face[2], face[0]), strict=True):
            edges.setdefault(tuple(sorted((i, j))), []).append(n)
    hgrad = [0.0, 0.0, 0.0]
    assert len(edges) == 30
    for e, (a, b) in edges.items():
        phi = math.acos(max(-1, min(1, dot(a, b))))
        j = 0 if 10 in e else 1 if 11 in e else 2
        hgrad[j] += phi / 2
    return dot(length, hgrad), hgrad


def gradients(length):
    u, v, m = length
    A, V = geometry(u, v, m)
    r = m / (2 * math.sin(math.pi / 5))
    b = 5 * r * r * math.sin(2 * math.pi / 5) / 2
    da = [5 * m * side / (2 * math.sqrt(side * side - m * m / 4)) for side in (u, v)]
    dv = [b * side / (3 * math.sqrt(side * side - r * r)) for side in (u, v)]
    da.append((2 * A - da[0] * u - da[1] * v) / m)
    dv.append((3 * V - dv[0] * u - dv[1] * v) / m)
    C, dC = curvature(length)
    return (A, V, C), (da, dv, dC)


def parallel_test(length, pressure):
    # dA_s=dA+2s dC; dV_s=dV+s dA+s² dC. Their simultaneous
    # null direction is their cross product. Orthogonality to the ordinary
    # entropy force is a necessary and sufficient local scalar-price test.
    _, (a, v, c) = gradients(length)
    poly = (det(pressure, a, v), 2 * det(pressure, c, v), -det(pressure, a, c))
    z, b, d = poly
    disc = b * b - 4 * z * d
    roots = []
    if disc >= 0:
        for sign in (-1, 1):
            s = (-b + sign * math.sqrt(disc)) / (2 * d)
            if s < 0:
                continue
            da = [i + 2 * s * k for i, k in zip(a, c, strict=True)]
            dv = [i + s * j + s * s * k for i, j, k in zip(v, a, c, strict=True)]
            tangent = [1, -dv[0] / dv[1], 0]
            eta = -dot(pressure, tangent) / dot(da, tangent)
            roots.append([s, eta])
    condition = det(a, v, c)
    # The Cramer coefficients resolve the ordinary covector on A,V,C
    # only when this particular asymmetric chart has full rank.
    split = [
        det(pressure, v, c) / condition,
        det(a, pressure, c) / condition,
        det(a, v, pressure) / condition,
    ]
    return poly, disc, roots, split
