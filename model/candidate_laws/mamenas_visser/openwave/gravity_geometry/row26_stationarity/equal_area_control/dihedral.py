"""Interval propagation of measured lengths through all physical mesh face normals."""

import math

from checks import Band
from curvature import gradients
from interval import sqrt5_constants


def square(q):
    lo = 0 if q.covers(0) else min(q.low**2, q.high**2)
    return Band(
        max(0, math.nextafter(lo, -math.inf)),
        math.nextafter(max(q.low**2, q.high**2), math.inf),
    )


def angular_gradient(length):
    u, v, m = length
    _, s1, _s2 = sqrt5_constants()
    R = m / (2 * s1)
    small = Band((math.sqrt(5) - 1) / 4 - 1e-15, (math.sqrt(5) - 1) / 4 + 1e-15)
    H = (square(m) - 4 * square(R) * square(small)) ** 0.5 / 2
    P = []
    for shift, level in ((0, H), (1, -H)):
        for i in range(5):
            a = (2 * i + shift) * math.pi / 5
            P.append(
                [
                    R * Band(math.cos(a) - 2e-15, math.cos(a) + 2e-15),
                    R * Band(math.sin(a) - 2e-15, math.sin(a) + 2e-15),
                    level,
                ]
            )
    P.extend(
        [
            [Band(0), Band(0), H + (square(u) - square(R)) ** 0.5],
            [Band(0), Band(0), -H - (square(v) - square(R)) ** 0.5],
        ]
    )
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces.extend([(10, i, j), (11, 5 + i, 5 + j), (i, j, 5 + i), (5 + i, 5 + j, j)])
    normals = {}
    for f in faces:
        a, b, c = (P[k] for k in f)
        e = [j - i for j, i in zip(b, a, strict=True)]
        g = [j - i for j, i in zip(c, a, strict=True)]
        h = [
            e[(j + 1) % 3] * g[(j + 2) % 3] - e[(j + 2) % 3] * g[(j + 1) % 3]
            for j in range(3)
        ]
        orient = sum(i * j for i, j in zip(h, a, strict=True))
        assert not orient.covers(0)
        norm = sum(map(square, h)) ** 0.5
        h = [(v if orient.low > 0 else -v) / norm for v in h]
        for i, j in zip(f, (f[1], f[2], f[0]), strict=True):
            normals.setdefault(tuple(sorted((i, j))), []).append(h)
    gradient = [Band(0), Band(0), Band(0)]
    for e, (f, g) in normals.items():
        x = sum(i * j for i, j in zip(f, g, strict=True))
        phi = Band(math.acos(min(1, x.high)) - 2e-14, math.acos(max(-1, x.low)) + 2e-14)
        k = 0 if 10 in e else 1 if 11 in e else 2
        gradient[k] += phi / 2
    return gradient


def surface_intervals(length, weights):
    u, v, m = length
    mid = [x.mid() for x in length]
    q, G = gradients(mid)
    c = angular_gradient(length)
    from interval import shape

    A, V = shape(u, v, m)
    _, s1, s2 = sqrt5_constants()
    R = m / (2 * s1)
    B = 5 * square(R) * s2 / 2
    da = [5 * m * x / (2 * (square(x) - square(m) / 4) ** 0.5) for x in (u, v)]
    dv = [B * x / (3 * (square(x) - square(R)) ** 0.5) for x in (u, v)]
    da.append((2 * A - da[0] * u - da[1] * v) / m)
    dv.append((3 * V - dv[0] * u - dv[1] * v) / m)
    dis = [x - z for x, z in zip(length, mid, strict=True)]
    C = Band(q[2] - 4e-13, q[2] + 4e-13) + sum(
        v * j for v, j in zip(c, dis, strict=True)
    )
    # Propagate the same three underlying physical lengths. Independent
    # boxes for A,V,C throw away the cancellations in the ordinary work.
    force = Band(
        sum(w * y for w, y in zip(weights, q, strict=True)) - 5e-12,
        sum(w * y for w, y in zip(weights, q, strict=True)) + 5e-12,
    )
    for i, z in enumerate(dis):
        g = weights[0] * da[i] + weights[1] * dv[i] + weights[2] * c[i]
        force += z * g
    return C, force
