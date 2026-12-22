"""Outward work bounds from golden coordinates, independent of the spectral sampler."""

import math
from mpmath import iv

from workspace import result
from interval_check import interval

G = (1 + iv.sqrt(5)) / 2
V = [
    iv.matrix(v)
    for v in [
        (0, 1, G),
        (1, G, 0),
        (-1, -G, 0),
        (0, -1, -G),
        (1, -G, 0),
        (G, 0, 1),
        (-G, 0, -1),
        (-1, G, 0),
        (0, 1, -G),
        (G, 0, -1),
        (-G, 0, 1),
        (0, -1, G),
    ]
]
IDENTITY = iv.eye(3)
X = [IDENTITY[:, j] for j in range(3)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rotation(e):
    a, b = [V[i] for i in e]
    w = (
        -iv.pi
        * (
            iv.sqrt(2) * (a + b)
            + iv.matrix(
                [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ]
            )
        )
        / 20
    )
    g = iv.sqrt(dot(w, w))
    n = w / g
    x, y, z = n
    h = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return n, g, IDENTITY + iv.sin(g) * h + (1 - iv.cos(g)) * h * h


def run():
    n, g, _ = rotation((4, 5))
    r = rotation((0, 1))[-1]
    a = rotation((0, 5))[-1]
    b = rotation((1, 5))[-1]
    frames = [IDENTITY]
    for _ in range(5):
        frames.append(r @ frames[-1])
    pairs = {}
    live = iv.mpf(0)
    sham = iv.mpf(0)
    for left in range(3):
        for right in range(3):
            native = iv.mpf(1) / 2 if left != right else iv.mpf(0)
            by_sign = []
            for sign in (0, 1):
                w = iv.mpf(0)
                for h in range(5):
                    f = frames[sign + h]
                    count = math.comb(4, h) * native**h * (1 - native) ** (4 - h)
                    u = f @ X[left]
                    v = f @ X[right]
                    p = (1 + dot(n, u) ** 2) / 4
                    for i, mid in enumerate((n, a @ n)):
                        q = (1 + dot(mid, v) ** 2) / 4
                        for j, final in enumerate((mid, b @ mid)):
                            w += (
                                count
                                * (p if i else 1 - p)
                                * (q if j else 1 - q)
                                * (1 - dot(n, final))
                                * g
                            )
                by_sign.append(w)
            live += (by_sign[0] * (1 - native) + by_sign[1] * native) / 9
            sham += (2 * by_sign[0] + by_sign[1]) / 27
            if left != right:
                pairs[left, right] = by_sign[1]
    ov = sum((1 if (b - a) % 3 == 2 else -1) * w for (a, b), w in pairs.items()) / 3
    weight = iv.ln(iv.mpf(3) / 2) / iv.ln(2)
    ordinary = pairs[0, 2] - pairs[1, 2] + weight * (pairs[0, 1] - pairs[0, 2])
    actual = live - sham
    assert ov.b < 0 < ordinary.a and (ov - ordinary / 3).b < 0
    return dict(
        precision=iv.dps,
        overlap=interval(ov),
        ordinary=interval(ordinary),
        work_per_ordinary_third=interval(ordinary / 3),
        ordinary_prediction_error=interval(ov - ordinary / 3),
        all_signs_live_minus_sham=interval(actual),
    )


if __name__ == "__main__":
    result("row19_overlap/intervals", run())
