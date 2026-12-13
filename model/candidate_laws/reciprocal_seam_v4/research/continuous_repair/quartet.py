"""Free neutral quartet. A finite preparation and rational moment certificate."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from ...runner import check
from ..tie_code.path import path, source
from .law import G

OUT = Path(__file__).with_name("quartet.json")
G0 = F(355, 452)
ERR = F(1, 10**7)
L = 16
# Triangular envelope for the first occupied site.
CENTRE = 216
WIDTH = 64


def gaps(n):
    return [m for m in product(range(n + 1), repeat=3) if sum(m) <= n]


def steps(m):
    """Rank, step direction, first-address shift and three new vacancy counts."""
    for j in range(4):
        for d in (-1, 1):
            n = list(m)
            if j > 0:
                n[j - 1] += d
            if j < 3:
                n[j] -= d
            if min(n) >= 0:
                yield j, d, d if j == 0 else 0, tuple(n)


def cost(m):
    return m[0] + 4 * m[1] + m[2]


def profile(limit=L):
    ms = gaps(limit)
    index = {m: i for i, m in enumerate(ms)}
    entries = []
    for i, m in enumerate(ms):
        visits = list(steps(m))
        entries.append((i, i, 16 - G * len(visits) - cost(m) / 108))
        for _, _, dx, n in visits:
            if n in index:
                entries.append((i, index[n], G * 1j**dx))
    rows, cols, vals = zip(*entries, strict=True)
    power = coo_matrix((vals, (rows, cols)), shape=(len(ms), len(ms))).tocsr()
    assert (power - power.conj().T).nnz == 0
    v = np.zeros(len(ms), complex)
    v[0] = 1
    for _ in range(1024):
        v = power @ v
        v /= np.linalg.norm(v)
    return {
        m: (round(float(x.real) * 10**8), round(float(x.imag) * 10**8))
        for m, x in zip(ms, v, strict=True)
    }


def turn(z, dx):
    a, b = z
    return ((a, b), (-b, a), (-a, -b), (b, -a))[dx % 4]


def inner(a, b):
    return a[0] * b[0] + a[1] * b[1]


def shifted(a, b, k):
    return a[0] + k * b[0], a[1] + k * b[1]


def envelope(x, width=WIDTH):
    return max(0, width - abs(x))


def corr(k, width):
    return sum(
        envelope(x, width) * envelope(x + k, width) for x in range(-width, width + 1)
    )


def moments(z, width=WIDTH):
    """Exact means of H0, H0², i[H0,X] before restoring the small error in π."""
    overlap = {k: corr(k, width) for k in range(-2, 3)}
    # Work with 108*denominator times the generator, and four times the centre.
    scale = 108 * G0.denominator
    gain = 108 * G0.numerator
    total = mean = square = speed = 0
    for m in gaps(max(map(sum, z)) + 1):
        v = z.get(m, (0, 0))
        total += overlap[0] * inner(v, v)
        coeff = defaultdict(lambda: (0, 0))
        coeff[0] = shifted(coeff[0], v, cost(m) * G0.denominator)
        for _, d, dx, n in steps(m):
            dest = turn(z.get(n, (0, 0)), dx)
            coeff[0] = shifted(coeff[0], v, gain)
            coeff[dx] = shifted(coeff[dx], dest, -gain)
            speed += gain * d * overlap[dx] * inner(v, turn(dest, -1))
        for dx, a in coeff.items():
            mean += overlap[dx] * inner(v, a)
            for dy, b in coeff.items():
                square += overlap[dx - dy] * inner(a, b)
    e = F(mean, scale * total)
    var = F(square, scale**2 * total) - e**2
    return e, var, F(speed, 4 * total * scale)


def root_upper(f):
    return F(isqrt(f.numerator * 10**24 // f.denominator) + 1, 10**12)


def bound(limit, e, sigma):
    """Best ramp certificate at each aperture, rounded upward on a fixed grid."""
    upper = [F(1)] * (limit + 1)
    for n in range(1, limit + 1):
        for r in range(n):
            # P(m>=n) from P(m>=r), with the first nonzero ramp at r+1.
            delta = F(r + 1, 108) - e
            if delta <= 0:
                continue
            b = 2 * (G0 + ERR) * upper[r] / (n - r) ** 2
            z = (sigma + root_upper(sigma**2 + 4 * delta * b)) / (2 * delta)
            if z < 1:
                upper[n] = min(upper[n], F(1 + (10**12 * z * z) // 1, 10**12))
    return upper


def deposited():
    return dict(
        zip(
            gaps(L),
            map(tuple, json.loads(OUT.with_name("profile.json").read_text())),
            strict=True,
        )
    )


def report(mounted=False):
    sites, _ = path(mounted)
    chart, _ = source()
    assert CENTRE - WIDTH >= 1 and CENTRE + WIDTH + L + 3 < len(sites) - 1
    z = deposited()
    assert all(
        max(abs(a - b) for a, b in zip(z[m], x, strict=True)) <= 1
        for m, x in profile().items()
    )
    e, var, speed = moments(z)
    sigma = root_upper(var) + 16 * ERR
    v = speed - 2 * ERR
    tails = bound(128 - 3, e, sigma)
    full = sum(inner(x, x) for x in z.values())
    together = sum(inner(x, x) for m, x in z.items() if all(a % 2 for a in m))
    return dict(
        whole_control_64=str(F(together, full)),
        release="20261203-electric-seams-v1",
        manifest_sha256=chart["manifest_sha256"],
        sites=len(sites),
        path_start=sites[0],
        path_end=sites[-1],
        centre=sites[CENTRE],
        gap_limit=L,
        width=WIDTH,
        relative_terms=len(z),
        profile_norm=sum(inner(x, x) for x in z.values()),
        energy=str(e),
        variance=str(var),
        speed=str(speed),
        energy_centre=float(e),
        rms_upper=float(sigma),
        speed_lower=float(v),
        retention={
            str(x): float(1 - tails[x - 3]) for x in (24, 32, 48, 64, 80, 96, 128)
        },
        displacement={
            str(t): float(v * t - 2 * (G0 + ERR) * sigma * t * t)
            for t in (1, 2, 4, 8, 16)
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    r = report(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(OUT.read_text()))
    print(r)
