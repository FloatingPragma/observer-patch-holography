"""Two BC launches with the same separate generator laws at the switch."""

import json
from fractions import Fraction as F
from pathlib import Path

from flint import acb, arb, ctx

from ..row_26 import q_generator as field

OUT = Path(__file__).with_suffix(".json")


def turn(j):
    """BC stay and hop, dropping the common initial electric phase."""
    g = arb.pi() / 4
    d = arb(j) / 108
    w = (g * g + d * d).sqrt()
    c = w.sin() / w
    phase = acb(0, -g - d).exp()
    return phase * acb(w.cos(), d * c), phase * acb(0, g * c)


def enclose(x, digits=12):
    scale = 10**digits
    lower = int((x * scale).floor().unique_fmpz())
    assert x >= arb(lower) / scale and x <= arb(lower + 1) / scale
    return [F(lower, scale), F(lower + 1, scale)]


def report():
    data = field.report()
    lo, hi = data["log_slope"]
    assert lo > 0
    with ctx.workprec(128):
        a, u = turn(4)
        b, v = turn(12)
        r = (a * b.conjugate()).real
        h = r / (1 + r)
        # Off-diagonal entries of (H_outer - H_BC)^3 / g^3.
        mixed = (u * b.conjugate() + a * v.conjugate()).real
        third = 4 * (h - (1 - h) * mixed)
        lower, upper = enclose(h)
        return {
            "manifest": data["manifest"],
            "stay_overlap": enclose(r),
            "weight_even": [lower, upper],
            "terminal_E_AB_times_E_CD_difference": enclose(16 * h),
            "noncommuting_cubic_difference_over_g3": enclose(third),
            "log_difference": [2 * lower * lo, 2 * upper * hi],
            "centred_difference": 0,
        }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
