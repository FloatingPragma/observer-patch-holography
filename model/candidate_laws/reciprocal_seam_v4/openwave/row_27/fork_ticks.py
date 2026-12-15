"""Source-free first-pass test on the registered nine-holder fork."""

import json
from math import asin, hypot, pi, sin, ulp
from pathlib import Path

from flint import arb, ctx
from ..row_23.star_lines import registration
from ..row_26 import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
G = pi / 4


def move(d, duration=1.0):
    w = hypot(G, d / 216)
    return (G * sin(duration * w) / w) ** 2


def duration(reading, d):
    w = hypot(G, d / 216)
    return asin(reading**0.5 * w / G) / w


def trials(j):
    """Exact branches until the first three turns across DG, GH, GI."""
    cb = move(-8)

    def enters(d):
        return (1 - move(d)) * move(0) + move(d) ** 2

    d3 = (1 - cb) * enters(9) + cb * enters(1)
    d4 = d3 * (1 - move(1))
    g4 = d3 * move(1)
    g5 = g4 * (1 - move(5 - 2 * j))
    g6 = g5 * (1 - move(-1 + 2 * j))
    return [d3, d4, g4, g5, g6]


def invert(h, i):
    """Profile over the first survival measurement on the short branch."""
    if not 0.45 < h < 0.55:
        raise ValueError("outside short calibration window")

    def residual(j):
        t = duration(h, 5 - 2 * j)
        return move(-1 + 2 * j, t) - i

    lo, hi = -1.0, 1.0
    # The decreasing profile can vanish at either endpoint. Allow double
    # roundoff in the ratios and sine inversion, in probability units.
    tol = 16 * ulp(1.0)
    if residual(lo) < -tol or residual(hi) > tol:
        raise ValueError("no joint solution in the specified loop interval")
    for _ in range(52):
        j = (lo + hi) / 2
        if residual(j) > 0:
            lo = j
        else:
            hi = j
    return j, duration(h, 5 - 2 * j)


def bounds():
    with ctx.workprec(96):
        g = arb.pi() / 4
        w = (g * g + arb("24.5", "24.5") / 216**2).sqrt()
        t = arb(1, ".1")
        v = g * g * (2 * w * t).sin() / w
        assert v > arb(".75") and v < arb(".8")

        def p(t):
            return (g * (w * t).sin() / w) ** 2

        assert p(arb(".90")) < arb(".45")
        assert p(arb("1.10")) > arb(".55")
        assert p(arb(".95")) > arb(".45")
        assert p(arb("1.05")) < arb(".55")


def report():
    bounds()
    _, loop = registration()
    data = {}
    for j in (-1, 0, 1):
        row = trials(j)
        d3, d4, g4, g5, g6 = row
        h, i = 1 - g5 / g4, 1 - g6 / g5
        pilot, t = invert(h, i)
        assert abs(pilot - j) < 1e-9 and abs(t - 1) < 1e-12
        data[str(j)] = dict(
            E_frequencies=[round(x, 14) for x in row],
            local_exits=[round(x, 14) for x in (h, i)],
            held_D_exit=round(move(1, t), 14),
            recovered_loop=round(pilot),
            recovered_action=round(t, 12),
        )
    return dict(
        manifest_sha256=n.reg.DIGEST,
        circuit=loop,
        marks=["D3", "D4", "G4", "G5", "G6"],
        settings=data,
        miss_fraction=round(1 - move(5) / move(3), 14),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
