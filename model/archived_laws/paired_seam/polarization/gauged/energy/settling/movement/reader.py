"""Predict the four retained amplitudes using only local phase and charge records."""

from dataclasses import dataclass
from math import sqrt

import numpy as np

from ......conversion import reciprocal, times
from ......reader import Band
from ....timing.reader import overlap
from ..occupation import product


ZERO = Band(0., 0.)
ONE = Band(1., 1.)


@dataclass(frozen=True)
class Settings:
    # All in the tick of 0. First link of the prepared path, signed modulo 13.
    residue: int
    rotated: Band    # local splitting of the transverse preparation at 0
    two: Band        # ordinary slope after two units of circulation
    five: Band       # ordinary slope after five units of circulation


@dataclass(frozen=True)
class Block:
    hop: Band
    rotate_x: Band
    rotate_a: Band
    flip_x: Band
    move: Band
    flip_a: Band

    def matrices(self):
        b, x, a = self.hop, self.rotate_x, self.rotate_a
        entries = [[ZERO, x, ZERO, b], [x, self.flip_x, b, ZERO],
                   [ZERO, b, self.move, a], [b, ZERO, a, self.flip_a]]
        middle = np.array([[sum(z)/2 for z in row] for row in entries])
        radius = max(sum(z.high-z.low for z in row) for row in entries)/2
        return middle, float(radius)


def read(witness, report, controls, winding):
    """The selected spin is the first in the charged weak slot at both homes."""
    if winding not in (0, 5, -5) or controls.residue not in (0, 3):
        raise ValueError("Outside the checked circulation and charge comparisons")
    if (report["start"]["mode"], report["start"]["change"],
            report["end"]["mode"], report["end"]["change"]) != (6, -1, 7, 1):
        raise ValueError("The launch does not match the standards")
    p = witness.scale.coefficients
    s, c = witness.scale.total, p.coupling
    cal = witness.cal
    m = p.bare[6].scale(.5)
    # The baseline cancels between two single settings with equal exchange.
    diff = cal.single[0, 6, 8]-cal.single[0, 6, 6]
    e = witness.radius
    w = product(Band(diff-e, diff+e).scale(.75), reciprocal(c))
    if w.low <= 0:
        raise ValueError("Unresolved spin transfer")
    t = Band(sqrt(w.low), sqrt(w.high))
    x = product(controls.rotated.scale(.5), reciprocal(ONE+times(c, s.scale(2)-m)))
    a = p.tilt[6]
    ordinary = Band(cal.base[0, 6]-e/2, cal.base[0, 6]+e/2)

    def price(phase):
        # The face gives weight 1+2/3 at 0.
        return product(ordinary-phase, reciprocal(times(c, p.bare[6]))).scale(.6)

    f = report["price"]
    if controls.residue == 0:
        f = overlap(f, ZERO)
    elif f.low <= 0:
        raise ValueError("Expected a resolved field price")
    background = ZERO if not winding else price(controls.five)
    if not winding:
        change = f
    elif not controls.residue or winding == 5:
        change = ZERO
    else:
        change = price(controls.two)-background

    # Field entering the initial occupied x and the final occupied A.
    fx = background.scale(5/3)+f.scale(1/6)
    fa = background.scale(5/3)+f.scale(5/6)+change.scale(2/3)
    factor = ONE+times(c, s.scale(2)-m.scale(4/3))
    hop = product(t, factor-product(c, (fx+fa).scale(.5)))
    gx = product(x, factor-product(c, fx))
    ga = product(a, factor-product(c, fa))
    offset = product(change, ONE+times(c, s.scale(2)-m.scale(2/3)))
    offset += product(f, times(c, m)).scale(2/3)
    shared = times(c, times(m, m)+w).scale(2/3)
    flip_x = ordinary-shared-product(times(c, m), fx).scale(2)
    flip_a = p.diagonal[6]-shared-product(times(c, m), fa).scale(2)
    return Block(hop, gx, ga, flip_x, offset, offset+flip_a)
