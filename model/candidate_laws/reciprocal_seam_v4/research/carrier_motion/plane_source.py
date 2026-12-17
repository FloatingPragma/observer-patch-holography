"""Planar pulse apparatus. Calculated matrix elements, no archive clicks.

Read the complex signs obtained from the two and four surface contractions.
The power series acts on the surface kernel before any position fit.
An independent planar-mode and finite-spacing audit is in plane_check.
"""

import json
from itertools import combinations, product

import numpy as np
from mpmath import mp

from .registration import HERE, digest

TICKS = 2**76
DIGITS = 10**24
SCALE = [2**26, 2**40]
DEGREE = 2**18 - 1
CTX = mp.clone()
CTX.dps = 52
SEED = 20261216072
COMMON = [(-0.5, 0.25), (0.75, 0.5), (0.375, -0.625)]
GROUPS = {
    "L": [(0.0, 0.0), (1.0, 0.0), (0.0, 0.75), (-0.5, -0.25), (0.5, -0.875)],
    "R": [(0.75, -0.25), (0.25, 0.75), (1.0, 0.5), (-0.5, 0.5), (-0.625, -0.5)],
}
OFFSETS = {"L": 13, "R": 37}
REFERENCE = {"L": 1, "R": 1j}
ORIENT = {"L": 1, "R": -1}


def pulses():
    # (tangential centre, exponential width, planar bias, odd gain, elapsed,
    # common complex amplitude). All launches are on the plane.
    result = []
    for xy in [(-0.5, -0.5), (0.5, -0.5), (-0.5, 0.5), (0.5, 0.5)]:
        for s in (-1, 1):
            result.append((xy, 1.0, (0.0, 0.0), s * 31 / 32, 0.25, 1))
    for k, (u, v) in enumerate([(1, 1), (-1, 1), (-1, -1), (1, -1)]):
        result.append(
            (
                (u / 4, -v / 2),
                1.0 + (k % 2) / 8,
                (u / 4, v / 8),
                (-1) ** k * 0.625,
                k / 4,
                1j,
            )
        )
    result.extend(
        [
            ((0.0, 0.0), 1.0, (0.0, 0.0), 0.0, 0.25, 1),
            ((0.0, 0.0), 1.0, (0.0, 0.0), 31 / 32, 0.25, -1),
            ((0.0, 0.0), 1.0, (0.0, 0.0), -31 / 32, 0.25, -1),
            ((0.0, 0.0), 1.0, (0.0, 0.0), 31 / 32, 2.25, -1),
            ((0.0, 0.0), 1.0, (0.0, 0.0), -31 / 32, 2.25, -1),
        ]
    )
    rng = np.random.default_rng(SEED)
    rng.shuffle(result)
    return result


def schedule():
    # Vary only the launch position on the surface, delay and sign.
    # There is no launch in the normal direction at a prescribed depth.
    batch = [
        ((x, y), 1, (0, 0), sign * 4095 / 4096, age, 1)
        for (x, y), (sign, age) in product(
            product(range(-4, 5, 2), repeat=2),
            ((1, 4), (-1, 4), (1, 2), (-1, 2), (1, 0)),
        )
    ]
    np.random.default_rng(SEED + 1).shuffle(batch)
    return pulses() + batch


def series(t):
    # Binary doubling of sum t^n and sum (n+1) t^n.
    a, b, p, m = 1, 1, t, 1
    while m <= DEGREE:
        a, b, p, m = (1 + p) * a, b + p * (b + m * a), p * p, 2 * m
    assert m == DEGREE + 1
    return a, b


def planar(point, elapsed, spec):
    origin, alpha, bias, gamma, age, amp = spec
    w = CTX.mpc(alpha, elapsed + age)
    xy = [CTX.mpc(x - y, -b) for x, y, b in zip(point, origin, bias, strict=True)]
    # In units of 4 pi, the scalar contraction is 1/sqrt(w²+xy²).
    # The 2+1 dimensional operator L = d_w² + d_x² + d_y² sends
    # S^-j to 2j(2j-1) S^(-j-1). Keep the resulting two series separate.
    s = w * w + sum(q * q for q in xy)
    t = gamma**2 / s
    assert abs(t) < 0.999512
    a, b = series(t)
    return amp * a / s, amp * 2j * gamma * b / (s * s)


def meter(h, pair):
    def number(z):
        assert abs(z) < 1
        return [int(CTX.nint(CTX.mpf(q) * DIGITS)) for q in (z.real, z.imag)]

    return [
        number(CTX.mpc(REFERENCE[h]) * v * sgn / k)
        for v, sgn, k in zip(pair, [1, ORIENT[h]], SCALE, strict=True)
    ]


def pilots(h):
    sites = [*GROUPS[h], *COMMON]
    # A reference pulse is emitted separately at each station. The two
    # fourth-power reference copies use the local sign convention on both ends.
    base = meter(h, (1, ORIENT[h] * 2))
    cal = (sites[0], 1.0, (0.0, 0.0), 0.0, 0.0, 1)
    wait = meter(h, planar(sites[0], 1, cal))
    distance = []
    for i, j in combinations(range(len(sites)), 2):
        q = planar(sites[i], 0, (sites[j], 1.0, (0.0, 0.0), 0.0, 0.0, 1))
        distance.append(meter(h, q)[0])
    return {"zero": base, "lag": TICKS, "delayed": wait[0], "links": distance}


def make():
    out = {}
    for h, points in GROUPS.items():
        cases = []
        for pulse in schedule():
            cases.append([meter(h, planar(x, 0, pulse)) for x in points[:4]])
        out[h] = {"pilots": pilots(h), "mark": OFFSETS[h] * TICKS, "cases": cases}
    return {
        "law": "Reciprocal Seam v4, regular planar free face limit",
        "scope": "Calculated complex transition signs on one common preparation per trial",
        "source": digest(HERE.parent / "conformal_path" / "normal_translation.py"),
        "digits": DIGITS,
        "scale": SCALE,
        "degree": DEGREE,
        "homes": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
