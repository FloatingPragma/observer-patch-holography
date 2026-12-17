"""Crossed surface tests on one regular-patch transition space.

Calculated interference means only. The hidden frames label test
functions on the original two Wick channels. No off-plane station is
needed within either team's own apparatus.
"""

import json
from itertools import combinations

from . import plane_source as bench
from .registration import HERE, digest

PIN = "cc2de96c332dbfb2f8eb907c580739a05f4f1a24447179f956af25aaad713ef1"
CTX = bench.CTX
SIGMA = CTX.mpf(1) / 8192
IDS = [0, 2, 3, 5, 14, 17, 20]
DELAYS = [0, 1, 4]
WRITES = {"L": bench.TICKS, "R": 3 * bench.TICKS // 4}
# Local (site, proper lag) pairs for the affine comparison.
CROSS = [(0, 0), (0, 1), (1, 0), (2, 0)]


def apparatus(h):
    # Underlying test parameters never enter the reader.
    if h == "L":
        return (0, 0, 0, 0), [[int(j == i) for j in range(4)] for i in range(4)]
    gamma = CTX.mpf(5) / 4
    u = [CTX.mpf(1) / 4, CTX.mpf(1) / 2, CTX.mpf(1) / 2]
    triad = [
        [u[j], *[int(i == j) + u[i] * u[j] / (gamma + 1) for i in range(3)]]
        for j in range(3)
    ]
    return (1.5, 0.5, -0.25, 0.75), [[gamma, *u], *triad]


def eta(x, y):
    return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:], strict=True))


def event(h, site, lag):
    origin, tetrad = apparatus(h)
    local = [lag, *[*bench.GROUPS[h], *bench.COMMON][site], 0]
    return [
        origin[i] + sum(tetrad[j][i] * local[j] for j in range(4)) for i in range(4)
    ]


def integral(receiver, site, lag, source, envelope):
    # The signed channels are derivative insertions in the two-point
    # integral. Each contraction uses a future-directed smoothing vector.
    x = event(receiver, site, lag)
    _, r = apparatus(receiver)
    z = [CTX.mpc(x[i] - source[i], -envelope[i] - SIGMA * r[0][i]) for i in range(4)]
    a = 1 / (-eta(z, z))
    return z, a, 2 * eta(z, r[3]) * a * a


def exchange(sender, receiver):
    _, s = apparatus(sender)
    width = [(1 - SIGMA) * k for k in s[0]]
    rows = []
    for i, (site, lag) in enumerate(CROSS):
        scalars = []
        receiver_odd = []
        for j, (station, delay) in enumerate(CROSS):
            z, a, b = integral(
                receiver, site, lag, event(sender, station, delay), width
            )
            pair = bench.meter(receiver, (a, b))
            scalars.append(pair[0])
            if i == 0:
                receiver_odd.append(pair[1])
            if j == 0:
                signed = -2 * bench.ORIENT[sender] * eta(z, s[3]) * a * a
                sender_odd = bench.meter(receiver, (signed, 0))[0]
        rows.append(
            {"scalar": scalars, "sender_odd": sender_odd, "receiver_odd": receiver_odd}
        )
    return rows


def packet(spec):
    xy, alpha, beta, g, age, amp = spec
    envelope = [alpha - SIGMA, *beta, g]
    out = []
    for lag in DELAYS:
        row = []
        for j in range(5):
            _, a, b = integral("R", j, lag, [-age, *xy, 0], envelope)
            row.append(bench.meter("R", (amp * a, amp * b)))
        out.append(row)
    return out


def self_test(h):
    # Local pilots include the displaced scalar and normal derivative,
    # as well as the mixed fourth-power comparison at coincidence.
    _, f = apparatus(h)
    envelope = [(1 - SIGMA) * v for v in f[0]]

    def shot(i, j, t):
        z, a, b = integral(h, i, t, event(h, j, 0), envelope)
        return z, a, b, bench.meter(h, (a, b))

    z, a, _, _ = shot(0, 0, 0)
    normal = -2 * eta(f[3], f[3]) * a * a - 8 * eta(z, f[3]) ** 2 * a**3
    return {
        "pilots": {
            "zero": bench.meter(h, (a, bench.ORIENT[h] * normal)),
            "lag": WRITES[h],
            "delayed": shot(0, 0, 1)[3][0],
            "links": [shot(i, j, 0)[3][0] for i, j in combinations(range(8), 2)],
        },
        "mixed": [shot(i, 0, t)[3][1] for i, t in CROSS],
    }


def directional():
    # A fixed pair of opposite broad beams per L axis. No fitted velocity.
    out = []
    for axis in range(1, 4):
        for sign in [-1, 1]:
            width = [1, 0, 0, 0]
            width[axis] = sign * CTX.mpf(4) / 5
            row = []
            for lag in [2, 3]:
                _, a, b = integral("R", 0, lag, event("L", 0, 0), width)
                row.append(bench.meter("R", (a, b))[0])
            out.append(row)
    return out


def make():
    assert digest(HERE / "plane_source.json") == PIN
    return {
        "scope": "regular planar limit, calculated transition signs, no archive clicks",
        "anchor": PIN,
        "local": {h: self_test(h) for h in ["L", "R"]},
        "directed": directional(),
        "source_width_complement": 8192,
        "marks": {h: bench.OFFSETS[h] * v for h, v in WRITES.items()},
        "held_marks": [(bench.OFFSETS["R"] + d) * WRITES["R"] for d in DELAYS],
        "cross": {a: exchange(a, b) for a, b in [("L", "R"), ("R", "L")]},
        "held": {str(i): packet(bench.schedule()[i]) for i in IDS},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
