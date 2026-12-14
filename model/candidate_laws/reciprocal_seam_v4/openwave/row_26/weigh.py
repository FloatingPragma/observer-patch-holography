"""Conditional mass comparison. No catalogue measurement enters this control."""

from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path

from . import annular_mass as ann

OUT = Path(__file__).with_suffix(".json")
UNIT = ann.UNIT


def enclose_ratio(reading, error):
    """Outer/inner proper intervals of the tagged signal on the specified exterior."""

    def inverse(z):
        if z < 1:
            raise ValueError("Ratio outside the nonnegative static branch")
        return (z * z - 1) / (z * z - Q(1, 2))

    return inverse(reading - error), inverse(reading + error)


def intersect(*intervals):
    lo, hi = max(x[0] for x in intervals), min(x[1] for x in intervals)
    if lo > hi:
        raise ValueError("No common static exterior")
    return lo, hi


def infer(report):
    # j is inward acceleration of the area radius on the probe's own clock.
    # Input channels are R*j at R and 2R, along with z and both ball gains.
    h = tuple(Q(t, UNIT) for t in ann.inverse(report, False))
    releases = [
        tuple(2 * x * x * Q(reading + sign, UNIT) for sign in (-1, 1))
        for x, reading in enumerate(report["release"], 1)
    ]
    z = enclose_ratio(Q(report["z"], UNIT), Q(1, UNIT))
    return intersect(h, z, *releases)


def difference(loaded, blank, apparatus=(Q(0), Q(0))):
    # Return Delta mu/R inclusive of all stated tolerances.
    u, v = loaded
    x, y = blank
    a, b = apparatus
    if a > b or u > v or x > y:
        raise ValueError("Reversed interval")
    return (u - y) / 2 - b, (v - x) / 2 - a


def synthetic(h, core):
    first = ann.forward(h / UNIT, core)
    z_squared = Q(2 * UNIT - h, 2 * (UNIT - h))
    return dict(
        ball_inner=first["ball_inner"],
        ball_outer=first["ball_outer"],
        z=isqrt(z_squared * UNIT**2 // 1),
        release=[h // 2, h // 8],
    )


def run():
    blank = synthetic(9000000, 1)
    loaded = synthetic(10000000, 1)
    base, target = infer(blank), infer(loaded)
    delta = difference(target, base)
    ambiguous = difference(target, base, (Q(0), Q(1, 2000)))
    return dict(
        scope="Synthetic matched-radius surveys with supplied exterior and controls",
        scale=UNIT,
        blank=blank,
        loaded=loaded,
        delta_mu_over_R=list(map(str, delta)),
        if_support_could_pay_whole_change=list(map(str, ambiguous)),
        v4_excitation_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
