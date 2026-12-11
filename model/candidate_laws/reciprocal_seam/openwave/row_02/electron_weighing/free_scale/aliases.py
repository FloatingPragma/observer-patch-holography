"""Reconstruct the signed six-site flight gain from fixed-time arrival counts."""
import json
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path

import numpy as np


HERE = Path(__file__).parent
WIDTH = F(1, 512)
PROBABILITY_ERROR = 1e-8
MAX_ACTION = 8192  # Domain of the explicit binary64 trigonometric enclosure.


def commutator_witness():
    """For L = graph Laplacian / 2 and V = wound energy minus its mean, [L,C]=V."""
    numerator = np.zeros((6, 6), dtype=np.int64)
    above = [[-5, -5, -8, -8, -9], [-8, -5, -9, -8], [-9, -5, -8], [-8, -5], [-5]]
    for j, row in enumerate(above):
        numerator[j, j + 1:] = row
    c4 = numerator - numerator.T
    diff = np.diff(np.eye(6, dtype=np.int64), axis=0)
    l2 = diff.T @ diff
    v4 = np.diag(np.arange(-5, 6, 2))
    assert np.array_equal(l2 @ c4 - c4 @ l2, 2 * v4)
    assert F(int((c4 * c4).sum()), 16) == F(777, 8) < 100
    return l2, v4


def sin_cos(theta):
    """Bounded-angle Taylor evaluation after quarter-turn reduction."""
    quarter = np.rint(theta / (np.pi / 2)).astype(np.int64)
    x = theta - quarter * (np.pi / 2)
    if np.max(np.abs(x)) >= 0.8:
        raise ArithmeticError("Quarter-turn reduction escaped its Taylor bound")
    xx = x*x
    c = s = np.ones_like(x)
    for k in range(8, 0, -1):
        c = 1 - xx*c/((2*k-1)*(2*k))
        s = 1 - xx*s/((2*k)*(2*k+1))
    s = x*s
    q = quarter % 4
    return np.choose(q, [s, c, -s, -c]), np.choose(q, [c, -s, -c, s])


def free_probabilities(action):
    """Six-site cosine modes with the exact sharp launch at zero-indexed site 2."""
    if len(action) == 0 or np.max(np.abs(action)) > MAX_ACTION:
        raise ValueError("Action outside the certified numeric domain")
    # Grid centres are exact dyadics below 8192. Binary64 sqrt(3)/2 and pi/2
    # here err by <2e-16 each. One phase multiply, at most 5216 quarter turns,
    # one multiply and one subtraction give reduced-angle error <7e-12.
    # |x|<0.8 bounds the degree-16/17 Taylor remainders by 1/18!. Eight
    # Horner steps add <1e-14 per quadrature. Each probability uses six terms
    # of modulus <=1/3 and two squares; the resulting error is <1e-8.
    # cos(k*pi/6), k=0,...,11. Product-to-sum gives each mode weight.
    h = 1.7320508075688772 / 2
    cos = np.array([1., h, .5, 0., -.5, -h, -1., -h, -.5, 0., .5, h])
    k = np.arange(6)
    sites = np.arange(6)[:, None]
    weights = (cos[((sites-2)*k) % 12] + cos[((sites+3)*k) % 12])/6
    weights[:, 0] = 1/6
    s, c = sin_cos(action[:, None] * cos[:6])
    return (c @ weights.T)**2 + (s @ weights.T)**2


def overlaps(a, b):
    return [(max(i, k), min(j, l)) for i, j in a for k, l in b if max(i, k) <= min(j, l)]


def scan(counts, shots, box, clock, intervals, width):
    """Keep every gain bin compatible with all six arrivals at this common dwell."""
    found = []
    for lo, hi in intervals:
        begin, end = int((lo*clock[0]) // width), ceil(hi*clock[1]/width)
        if end * width > MAX_ACTION:
            raise ValueError("Clock/counts require a larger certified scan domain")
        # |p'(s)| <= 2||L-I|| <= 2, hence probability radius <= width per bin.
        threshold = float(box + width) + PROBABILITY_ERROR
        starts = []
        for offset in range(begin, end, 16384):
            grids = np.arange(offset, min(offset + 16384, end), dtype=np.int64)
            center = (grids + .5)*float(width)
            p = free_probabilities(center)
            fits = (np.abs(p - np.asarray(counts)/shots) <= threshold).all(axis=1)
            starts.extend(int(i) for i in grids[fits])
        if starts:
            left = last = starts[0]
            for i in starts[1:]:
                if i > last + 1:
                    found.append((left*width/clock[1], (last+1)*width/clock[0]))
                    left = i
                last = i
            found.append((left*width/clock[1], (last+1)*width/clock[0]))
    return sorted(set(overlaps(intervals, found)))


def wound_enclosure(rate, clock):
    """Exact rational Taylor disk at the midpoint plus a uniform Duhamel margin."""
    l2, v4 = commutator_witness()
    t, j = sum(clock)/2, sum(rate)/2
    # Subtract J*I and the mean of the six occupied-site electric energies.
    h = [[j*(F(int(l2[r,c]),2) - int(r == c)) + F(int(v4[r,c]),4)
          for c in range(6)] for r in range(6)]
    x = [F(i == 2) for i in range(6)]
    re, im = x.copy(), [F(0)]*6
    for order in range(1, 41):
        x = [t * sum(a*b for a,b in zip(row, x, strict=True)) / order for row in h]
        part = im if order % 2 else re
        for i,v in enumerate(x):
            part[i] += (1,-1,-1,1)[order % 4] * v
    # Integral remainder of unitary evolution, ||H|| <= |J|+5/4.
    rem = (t*(abs(j) + F(5,4)))**41/factorial(41)
    dt, dj = (clock[1] - clock[0])/2, (rate[1] - rate[0])/2
    # The difference in any effect probability is at most the pure-state trace
    # distance, bounded by the norm difference of the two unit vectors.
    margin = 2*rem + rem**2 + t*dj + dt*(max(map(abs, rate)) + F(5,4))
    return [(x*x+y*y-margin, x*x+y*y+margin) for x,y in zip(re, im, strict=True)]


def reconstruct(receipt, label):
    commutator_witness()
    if receipt["relative_electric_energies"] != {
            "balanced": ["0"]*6, "wound": list(map(str, (F(i,2) for i in range(6))))}:
        raise ValueError("The fixed-dwell commutator applies to the booked six-site energies")
    data = receipt["plates"][label]["observations"]
    panels = [data[key] for key in ("weigh", "late", "electric_control")]
    shots, box = receipt["shots_per_panel"], F(str(receipt["uniform_probability_radius_upper"]))
    for panel in panels:
        if (len(panel["path"]) != 6 or panel["path"] != panels[0]["path"]
                or panel["source"] != panel["path"][2] or len(panel["counts"]) != 6
                or min(panel["counts"]) < 0 or sum(panel["counts"]) != shots):
            raise ValueError("Mismatched six-site source, path or counts")
        births = panel["counts_by_birth_branch"]
        if (len(births) != 4 or any(len(row) != 6 for row in births)
                or any(type(n) is not int or n < 0 for row in births for n in row)
                or [sum(col) for col in zip(*births)] != panel["counts"]):
            raise ValueError("Address totals disagree with the four recorded births")
    if ([p["clock_event"] for p in panels] != [0,1,1]
            or [p["area"] for p in panels] != ["balanced", "balanced", "wound"]):
        raise ValueError("The cap requires a free and a wound booking with common marked exposure")
    clocks = [tuple(F(str(t)) for t in row["elapsed"]) for row in receipt["clock"]]
    if len(clocks) != 2 or any(len(c) != 2 or not (0 < c[0] <= c[1]) for c in clocks):
        raise ValueError("Expected two calibrated positive clock intervals")
    delta = max(F(abs(a-b), shots) for a,b in zip(panels[1]["counts"], panels[2]["counts"], strict=True)) - 2*box
    if delta <= 0:
        return {"status": "no high-gain exclusion"}
    # W(t)=exp(iJLt)exp(-i(JL+V)t).  The interaction-picture derivative of
    # exp(iJLt) C exp(-iJLt) equals iJ exp(iJLt)V exp(-iJLt).
    # Integration by parts: ||W-I|| <= (2||C||+t||C V||)/|J|.
    cap = (20 + F(25,2)*clocks[1][1]) / delta
    intervals = [(F(0), cap)]
    counts_of_ranges = []
    for idx, width in [(0, WIDTH), (1, WIDTH), (0, WIDTH/32), (1, WIDTH/32)]:
        intervals = scan(panels[idx]["counts"], shots, box, clocks[idx], intervals, width)
        counts_of_ranges.append(len(intervals))
    # Return/arrival probabilities of the free path alone are even in J.
    # Compare both signs of each surviving magnitude with the dated wound table.
    result = []
    for low, high in intervals:
        for candidate in [(low, high), (-high, -low)]:
            theory = wound_enclosure(candidate, clocks[1])
            if all(a <= F(n, shots)+box and F(n, shots)-box <= b
                   for (a,b),n in zip(theory, panels[2]["counts"], strict=True)):
                result.append(candidate)
    return {"status": "bounded", "absolute_gain_ceiling": cap,
            "free_range_counts": counts_of_ranges, "signed_gain": result}


if __name__ == "__main__":
    receipt = json.loads((HERE/"flight.json").read_bytes())
    for plate in receipt["plates"]:
        print(plate, json.dumps(reconstruct(receipt, plate), default=str))
