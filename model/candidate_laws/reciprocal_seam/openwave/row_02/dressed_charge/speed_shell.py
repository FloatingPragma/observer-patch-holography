"""Infer guide inertia and test a common free shell using only gains and speeds."""

from fractions import Fraction
import json
from math import sqrt

import numpy as np

from . import recoil_clock as rc

SEED = 266124
HOLDS = (1, 2, 4)
K_RADIUS = Fraction(6, 10**6)
V_RADIUS = Fraction(8, 10**4)
BATCHES = 16


class Counter(rc.Meter):
    """Retain the binary records and the cost of each conditional comparison."""

    def __init__(self, rng):
        super().__init__(rng)
        self.counts = []

    def frequency(self, p, keep=1.):
        before = self.failures
        draw = super().frequency
        total = sum(draw(p, keep) for _ in range(BATCHES))
        self.counts.append((int(total * rc.SHOTS), self.failures - before))
        return total / BATCHES


def transfer(k, m):
    return k * (k + 2*m)


def factor(k, m):
    return transfer(k, m) / (k + m)**2


def coefficient(point, m, side, band):
    """Directed bound for the squared guide gain or squared limiting speed."""
    k, v = point
    base = (v + side*V_RADIUS)**2 / factor(k - side*K_RADIUS, m)
    return base + transfer(k + side*K_RADIUS, m) if band else base


def interval(first, second, *, band):
    """Enclose every positive solution of the two measured equations."""
    a, u = first
    b, v = second
    if not (K_RADIUS < a < b - 2*K_RADIUS and V_RADIUS < u < v - 2*V_RADIUS):
        raise ValueError("Unresolved positive increments or rising speeds")

    bounds = []
    for side in (1, -1):
        # The difference times two positive linear denominators has one sign change.
        slope = (u + side*V_RADIUS)**2 / (a - side*K_RADIUS)
        slope -= (v - side*V_RADIUS)**2 / (b + side*K_RADIUS)
        if band:
            slope -= 4*(b - a - 2*side*K_RADIUS)
        if slope <= 0:
            raise ValueError("No resolved finite upper scale")

        def difference(m):
            return coefficient(first, m, side, band) - coefficient(second, m, -side, band)

        low, high = Fraction(0), Fraction(1)
        while difference(high) < 0:
            high *= 2
        for _ in range(44):
            mid = (low + high) / 2
            if difference(mid) < 0:
                low = mid
            else:
                high = mid
        bounds.append(low if side == 1 else high)
    return bounds


def infer(readings):
    """Use neither the electric calibration nor the programmed kick strengths."""
    first, second, third = [(Fraction(float(k)), Fraction(float(v))) for k, v in readings]
    shell_a = interval(first, second, band=False)
    shell_b = interval(second, third, band=False)
    lo, hi = interval(first, second, band=True)
    j2_lo = coefficient(second, lo, -1, True)
    j2_hi = coefficient(second, hi, 1, True)
    k_lo, k_hi = third[0] - K_RADIUS, third[0] + K_RADIUS
    floor = j2_lo - transfer(k_hi, hi)
    if floor <= 0:
        raise ValueError("Unresolved speed at four holds")
    v2_lo = factor(k_lo, hi) * floor
    v2_hi = factor(k_hi, lo) * (j2_hi - transfer(k_lo, lo))
    return dict(
        edge=[float(lo), float(hi)],
        exchange=[sqrt(j2_lo), sqrt(j2_hi)],
        inertia=[float(lo/j2_hi), float(hi/j2_lo)],
        speed_at_four=[sqrt(v2_lo), sqrt(v2_hi)],
        speed_compatible=(third[1] - V_RADIUS)**2 <= v2_hi
        and (third[1] + V_RADIUS)**2 >= v2_lo,
        rest_12=list(map(float, shell_a)),
        rest_24=list(map(float, shell_b)),
        rest_disjoint=max(shell_a[0], shell_b[0]) > min(shell_a[1], shell_b[1]),
    )


def run():
    rng = np.random.default_rng(SEED)
    panels = []
    for gain in (1., .5):
        meter = Counter(rng)
        readings = [rc.reading(n, False, gain, meter) for n in HOLDS]
        panels.append(dict(gain=gain, readings=readings, counts=meter.counts,
                           inference=infer(readings)))
    return dict(seed=SEED, holds=HOLDS, accepted=rc.SHOTS*BATCHES, panels=panels)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
