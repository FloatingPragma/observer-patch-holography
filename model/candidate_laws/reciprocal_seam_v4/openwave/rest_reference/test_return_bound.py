"""Enclose the sharp return and witness directly from two-site rotations."""

import json
from pathlib import Path

from mpmath import iv

from ...runner import check
from . import return_bound as r

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)


def advance(v, u):
    v = list(v)
    d, g = iv.mpf(u) / 27, iv.pi / 4
    w = iv.sqrt(g**2 + d**2)
    c, s = iv.cos(w), iv.sin(w) / w
    for start, idle in [(0, 6), (1, 0)]:
        v[idle] *= iv.exp(-2j * d * (idle - 3))
        for i in range(start, 6, 2):
            a, b = v[i : i + 2]
            h = iv.exp(-1j * (g + (2 * i - 5) * d))
            v[i] = h * ((c + 1j * d * s) * a + 1j * g * s * b)
            v[i + 1] = h * ((c - 1j * d * s) * b + 1j * g * s * a)
    return v


def sharp(j):
    return [iv.mpc(int(i == j)) for i in range(7)]


def free_column(j):
    # The seven free angles are distinct on the branch [0, pi).
    angles = [iv.mpf(0)]
    for k in range(1, 7):
        x = iv.cos(iv.pi * k / 7)
        angles.append(iv.pi / 2 - 2 * iv.atan2(x, iv.sqrt(2 - x**2)))
    roots = [iv.exp(-1j * w) for w in angles]
    col = [iv.mpc(0)] * 7
    for i in range(1, 7):
        v = sharp(j)
        for k, z in enumerate(roots):
            if k != i:
                v = [
                    (b - z * a) / (roots[i] - z)
                    for a, b in zip(v, advance(v, 0), strict=True)
                ]
        col = [a + b * angles[i] for a, b in zip(col, v, strict=True)]
    return col


def square(z):
    return z.real**2 + z.imag**2


def test_interval_certificate():
    previous = iv.dps
    try:
        iv.dps = 40
        k, h = free_column(5), free_column(6)
        y = advance(sharp(6), -1)
        a, b = advance(sharp(5), -1)[6], y[6]
        # Diagonals and upper off-diagonal of D + (5/2)L - (9/20)I.
        left = (k[5] - h[6]).real + iv.mpf(4) / 27 + 2.5 * square(a) - iv.mpf(9) / 20
        right = 2.5 * square(b) - iv.mpf(9) / 20
        off = h[5] + 2.5 * iv.mpc(a.real, -a.imag) * b
        assert left > iv.mpf("0.93")
        assert left * right - square(off) > iv.mpf("0.012")
        p = square(advance(y, -1)[6])
        assert iv.mpf("0.16765469") < p < iv.mpf("0.16765470")
        assert abs(p - SAVED["return_probability"]) < 1e-13
        assert square(b) > iv.mpf("0.50")
        assert square(a) * square(y[5]) + square(b) ** 2 > iv.mpf("0.37")
    finally:
        iv.dps = previous
