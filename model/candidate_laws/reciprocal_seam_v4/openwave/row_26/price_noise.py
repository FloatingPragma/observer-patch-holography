"""Active price variance and the next switch on the nine-holder singlet."""

from functools import cache
from itertools import combinations
from math import log
import json
from pathlib import Path

import numpy as np
import sympy as s

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
LAYERS = (("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB"))
SWITCHES = (("DG", "GH"), ("GH", "GI"), ("BF", "AB"))


def scores(u, v):
    """Unbiased K_logical and Z expectation scores from two sharp odd bits."""
    if u not in (0, 1) or v not in (0, 1):
        raise ValueError("two binary answers required")
    k = log(27 / 10) + log(10) * (u + 2 * v) / 3 - (2 / 3) * log(32 / 5) * (u - v) ** 2
    return k, log(27) - k


def changed(first, second):
    """Four times the effect of unequal odd readings."""
    a, b = map(n.swap, (first, second))
    return 2 * n.EYE - a @ b - b @ a


def responses(real, imag):
    unit = n.EYE.astype(object)
    # Y_k / 42, with the trace removed before each drive.
    a, b = (42 * x - x.trace() * unit for x in (real, imag))
    den = 42**2 * n.DEN

    def trace(op):
        return s.Rational(int(np.sum(a * op.T)), den)

    switch = [trace(changed(*edges)) / 4 for edges in SWITCHES]
    displays = []
    for layer in LAYERS:
        for edge in layer:
            t = n.swap(edge)
            a, b = a + t @ a @ t - t @ b + b @ t, b + t @ b @ t + t @ a - a @ t
            den *= 2
        assert all(trace(n.swap(i + j)) == 0 for i, j in combinations(n.LABELS, 2))
        if len(layer) == 2:
            x, y = map(n.swap, layer)
            displays.append(trace(x @ y) / 16)
    assert [trace(changed(*edges)) / 4 for edges in SWITCHES] == switch
    return displays, switch


@cache
def matrices():
    powers = n.powers()
    cols = [responses(*(x[2 * k - 1] for x in powers)) for k in range(1, 5)]
    return tuple(s.Matrix(rows).T for rows in zip(*cols, strict=True))


def gain(a):
    return [sum(map(abs, row)) for row in a.tolist()]


def report():
    joint, switch = matrices()
    unmix = joint[:, :3].inv()
    held = switch[:, :3] * unmix
    # A normalized fourth direction hiding from all three variance readings.
    blind = joint.nullspace()[0]
    blind /= 16 * sum(map(abs, blind))
    assert joint * blind == s.zeros(3, 1) and all(switch * blind)
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        visits=LAYERS[2:],
        switches=SWITCHES,
        harmonics=[1, 2, 3, 4],
        joint_slopes=joint.tolist(),
        variance_slopes=(8 * joint).tolist(),
        switch_slopes=switch.tolist(),
        first_three=dict(
            inverse=unmix.tolist(),
            held_switch=held.tolist(),
            drive_error_gain=list(map(float, gain(unmix))),
            switch_error_gain=list(map(float, gain(held))),
        ),
        blind_drive=list(blind),
        blind_switch_changes=list(switch * blind),
        blind_switch_decimal=list(map(float, switch * blind)),
        first_arm_plus_minus=dict(
            joint=list(joint[:, 0] / 4), switch=list(switch[:, 0] / 4)
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
