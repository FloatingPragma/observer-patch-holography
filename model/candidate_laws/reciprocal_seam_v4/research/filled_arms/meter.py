"""Infer a gap from two moving ports, without input from the stationary comparison."""

from math import acos, asin, atan2, ceil, floor, log, pi, sin, sqrt

import numpy as np


def transfer(rates, error=1e-10):
    """Return a frequency interval on the lower half of the clock."""
    p, q = map(float, rates)
    if not (0 <= error < p and error < q and max(p, q) <= 1):
        raise ValueError("Unresolved transfer probabilities")
    u = (q-error)/(4*(p+error))
    v = (q+error)/(4*(p-error))
    if not 0 < u <= v < 1:
        raise ValueError("Incompatible second count")
    return asin(sqrt(1-v)), asin(sqrt(1-u))


def infer(rates, error=1e-10):
    """Five stations per arm. The pitches give squared sines 1/4 and 3/4."""
    if np.shape(rates) != (2, 2):
        raise ValueError("Supply both ports on two counts")
    (a, b), (c, d) = [transfer(row, error) for row in rates]
    mass2 = ((3*a*a-d*d)/2, (3*b*b-c*c)/2)
    speed2 = ((c*c-b*b)/2, (d*d-a*a)/2)
    if min(mass2[0], speed2[0]) <= 0:
        raise ValueError("No resolved positive intercept and slope")
    # The ratios fix the frequencies. The absolute counts test the mixing.
    for k, (lo, hi), row in zip((1, 3), ((a, b), (c, d)), rates, strict=True):
        lower = k*speed2[0]*(sin(hi)/hi)**2
        upper = k*speed2[1]*(sin(lo)/lo)**2
        if not lower-error <= row[0] <= upper+error:
            raise ValueError("Incorrect mixing at the measured frequencies")
    gap = tuple(2*sqrt(x) for x in mass2)
    speed = tuple(sqrt(x) for x in speed2)
    inertia = gap[0]/(2*speed2[1]), gap[1]/(2*speed2[0])
    return dict(pair=gap, slope=speed, inertia=inertia)


def angles(result):
    """Choose the lower line for odd sites of lower price and negative hopping."""
    gap = sum(result["pair"])/2
    g = sum(result["slope"])/2
    return [atan2(4*g*sin(k*pi/6), gap)/2 for k in (1, 2)]


def phase(table, error=1e-10):
    """Read both complex overlaps before cancelling the common phase."""
    p = np.asarray(table, dtype=float)
    if not 0 <= error < 1/6 or p.shape != (3, 4) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Expected three four-setting probability banks")
    v = p @ np.array([1, -1, 1j, -1j])
    raw, reference = v[0], v[1]+v[2]
    if max(abs(abs(x)-1) for x in (raw, reference)) > 6*error + 1e-12:
        raise ValueError("Lost interference")
    return raw, reference, raw*reference.conjugate()


def recoil_gap(rates, error=1e-10):
    """Use only the two end-load contrasts at counts zero and one per wave."""
    p = np.asarray(rates, dtype=float)
    if p.shape != (2, 2, 2) or not np.all((0 <= p) & (p <= 1)) or error < 0:
        raise ValueError("Supply the two pairs of turns on each line")
    bounds = []
    for u, v in p[:, :, 0] - p[:, :, 1]:
        h = 2*error
        if abs(u) <= h:
            raise ValueError("Unresolved initial contrast")
        ratios = [(v+i)/(u+j) for i in (-h, h) for j in (-h, h)]
        if min(ratios) < -1 or max(ratios) > 1:
            raise ValueError("Incompatible clock contrast")
        bounds.append((acos(max(ratios)), acos(min(ratios))))
    (a, b), (c, d) = bounds
    if c*c <= 3*b*b or 3*a <= d:
        raise ValueError("Positive recoil intercept is unresolved")
    return (c*c-3*b*b)/(3*b-c), (d*d-3*a*a)/(3*a-d)


def sampled_clock(counts, trials, risk=.01):
    """Unwrap only a unique intersection with the shorter-delay constraints."""
    if not counts or not isinstance(trials, int) or trials <= 0 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    error = sqrt(log(24*len(counts)/risk)/(2*trials)) + 1e-10
    if 6*error >= 1:
        raise ValueError("Insufficient trials")
    spread = asin(2*sqrt(2)*error) + asin(4*sqrt(2)*error)
    lo, hi = -pi, pi
    for t, hits in sorted(counts.items()):
        hits = np.asarray(hits)
        if not isinstance(t, int) or t <= 0 or hits.dtype.kind not in "iu":
            raise ValueError("Use positive delays and integer report counts")
        centre = np.angle(phase(hits/trials, error)[2])
        first = ceil((t*lo - centre - spread)/(2*pi))
        last = floor((t*hi - centre + spread)/(2*pi))
        if first != last:
            raise ValueError("Missing or ambiguous phase continuation")
        lifted = centre + 2*pi*first
        lo = max(lo, (lifted-spread)/t)
        hi = min(hi, (lifted+spread)/t)
    return lo, hi
