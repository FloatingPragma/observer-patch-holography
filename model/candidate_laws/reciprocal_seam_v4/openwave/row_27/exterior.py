"""Conditional radial survey to clock, release and bending intervals. Exact rational bounds."""

from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9


def root(x):
    """Enclose a nonnegative rational square root, outwards."""
    n = isqrt(x * UNIT**2 // 1)
    return Q(n, UNIT), Q(n + 1, UNIT)


def window(h, rho, e):
    """Exterior on R..2R with independent boundary and directional allowances."""
    assert min(h, rho, e) >= 0
    a, b = h - rho - 7 * e / 3, h + rho + 7 * e / 3
    floor = 1 - b
    # Rest and one radial boost bound |u+v| by 9e/8 and |v| by 17e/8.
    v = 17 * e / 8
    assert floor > 0 and a > 8 * v
    drift = 3 * (9 * e / 8) / (4 * floor)
    assert drift < 1
    z0 = root((1 - b / 2) / (1 - h + rho))[0] * (1 - drift)
    z1 = root((1 - a / 2) / (1 - h - rho))[1] / (1 - drift)
    s = Q(1, 2)
    assert s * z1 < 1
    gain = z1 * root((1 - s**2) / (1 - (s * z1) ** 2))[1]
    outer, inner = root(1 - s**2 / 4), root(1 - s**2)
    i0, i1 = (outer[0] - inner[1]) / s, (outer[1] - inner[0]) / s
    return {
        "outer_ticks_per_inner": (z0, z1),
        "outer_bearing_sine": (s * z0 / 2, s * z1 / 2),
        "control_flat_space_same_clocks_radians": (
            i0 * (a - 8 * v) / 2,
            i1 * gain * (b + 8 * v) / (2 * floor),
        ),
        "control_same_space_flat_clocks_radians": (
            i0 * a / 2,
            i1 * b / (2 * floor),
        ),
        "bend_radians": (
            i0 * (a - 4 * v / floor),
            i1 * gain * (b + 4 * v) / floor,
        ),
        "twice_inward_acceleration_times_R_x_squared": (
            a - 8 * v,
            (b + 8 * v) / root(floor)[0],
        ),
    }


def run():
    inputs = {"h": 10_000, "rho": 1, "e": 1}
    bounds = window(**{k: Q(x, 10**6) for k, x in inputs.items()})
    return {
        "scope": "Conditional static exterior example, no v4 measurement",
        "inputs_per_million": inputs,
        "unit": UNIT,
        "intervals": {
            k: [lo * UNIT // 1, -(-hi * UNIT // 1)] for k, (lo, hi) in bounds.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
