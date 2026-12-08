"""Reconstruct the two-word clock from its owners' matched query probabilities."""

import math
from fractions import Fraction


def square(band):
    a, b = band
    return (0 if a <= 0 <= b else min(a*a, b*b), max(a*a, b*b))


def probability_band(value, allowance):
    value = Fraction(str(value))
    lo, hi = max(0, value - allowance), min(1, value + allowance)
    if lo > hi:
        raise ValueError("Query weight outside its probability allowance")
    return lo, hi


def decimal_band(low, high):
    """Round outwards to the displayed eight decimal places."""
    scale = 10**8
    return [math.floor(low*scale)/scale, math.ceil(high*scale)/scale]


def phase_arcs(cosine, sine_sign):
    # Round outwards before acos, including where its derivative is unbounded.
    lo, hi = cosine
    phi_lo = math.acos(min(1, math.nextafter(float(hi), math.inf)))
    phi_hi = math.acos(max(-1, math.nextafter(float(lo), -math.inf)))
    # Report in turns. The endpoints 0 and 1 designate the same clock reading.
    lo = max(0.0, phi_lo / math.tau - 1e-14)
    hi = min(0.5, phi_hi / math.tau + 1e-14)
    arcs = []
    if sine_sign[1] >= 0:
        arcs.append(decimal_band(lo, hi))
    if sine_sign[0] <= 0:
        arcs.append(decimal_band(1-hi, 1-lo))
    return arcs


def reconstruct(initial, final, probability_allowance):
    """Read the generator coefficient and the clock phase modulo one turn.

    The commissioned preparation is w0 and the analyzer angle is -pi/2.
    The input contains no exposure, link setting, owner sign or reference rate.
    """
    error = Fraction(str(probability_allowance))
    if not 0 <= error < 1:
        raise ValueError("Invalid probability allowance")
    p0 = probability_band(initial["flux"], error)
    e0 = probability_band(initial["phase"], error)
    if p0[1] != 1 or not e0[0] <= Fraction(1, 2) <= e0[1]:
        raise ValueError("Initial readings exclude the commissioned preparation")
    p = probability_band(final["flux"], error)
    e = probability_band(final["phase"], error)
    y = probability_band(final["phase_y"], error)

    # The three terminal projectors measure mutually perpendicular Bloch axes.
    coordinates = [square((2*lo-1, 2*hi-1)) for lo, hi in (p, e, y)]
    if not sum(lo for lo, _ in coordinates) <= 1 <= sum(hi for _, hi in coordinates):
        raise ValueError("The three terminal queries exclude a pure clock orbit")

    # H = E + lambda P conserves the sum of its two readings.
    d_lo, d_hi = p0[0]-p[1], p0[1]-p[0]
    if d_lo <= 0:
        return {"status": "unresolved flux displacement"}
    b_lo, b_hi = e[0]-e0[1], e[1]-e0[0]
    slopes = [b/d for b in (b_lo, b_hi) for d in (d_lo, d_hi)]
    coefficient = min(slopes), max(slopes)
    l2_lo, l2_hi = square(coefficient)
    # cos(phi) = 1 - 2 (1 + lambda^2) D. The sign of sin(phi) is the
    # sign of 1 - 2 p_Y at the commissioned negative analyzer angle.
    cos_lo = max(-1, 1 - 2*(1+l2_hi)*d_hi)
    cos_hi = min(1, 1 - 2*(1+l2_lo)*d_lo)
    if cos_lo > cos_hi:
        raise ValueError("Counted displacement excludes the two-word orbit")
    return {"status": "resolved", "coefficient": decimal_band(*coefficient),
            "phase_turns_mod_one": phase_arcs((cos_lo, cos_hi), (1-2*y[1], 1-2*y[0]))}
