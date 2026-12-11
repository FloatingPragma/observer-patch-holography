"""Reconstruct the signed six-site flight gain from fixed-time arrival counts."""
import json
from fractions import Fraction as F
from math import asin, ceil, factorial, floor, log, pi, sqrt
from pathlib import Path

import numpy as np

if __package__:
    from . import display
else:
    import display


HERE = Path(__file__).parent
WIDTH = F(1, 512)
PROBABILITY_ERROR = 1e-8
MAX_ACTION = 8192  # Domain of the explicit binary64 trigonometric enclosure.
WORD_DIGEST = "90b8d9bbff8dae99c60afd1bddc31b5eb91e4126d5193d27a011cf6ed4e61ea4"
MANIFEST_DIGEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def dimer_angle(q):
    # Use a sine argument below 1/sqrt(2), including at both endpoint probabilities.
    if q <= F(1,2):
        return 2*asin(sqrt(float(q)))
    return pi - 2*asin(sqrt(float(1-q)))


def fixed_calibration(receipt):
    """Reconstruct the two elapsed intervals from receiver counts and clock settings."""
    shots = receipt["shots_per_panel"]
    if type(shots) is not int or shots <= 0 or not receipt["plates"]:
        raise ValueError("Expected a positive commissioned trial count and a registered plate")
    # 100 covers the registered experiment. Larger plate sets get enough tails
    # for every address in the three fixed panels and every neutral clock.
    events = max(100, 4*len(display.ARMS) + 3*len(display.PATH)*len(receipt["plates"]))
    radius = sqrt(log(2*events/.01)*float(F(1, 2*shots))) + display.NUMERIC_ALLOWANCE
    box = F(ceil(radius*10**8), 10**8)
    elapsed, status = display.reference_clock(receipt["timer"], shots, radius)
    if status != "resolved":
        return shots, box, None
    fixed = receipt["clock"]
    if len(fixed) != 2:
        raise ValueError("Expected both booked fixed-exposure clock banks")
    intervals = []
    for multiplier, bank in zip((F(1), F(23,10)), fixed, strict=True):
        counts = bank["transferred"]
        if (type(bank["trials_per_arm_direction"]) is not int or bank["trials_per_arm_direction"] != shots
                or not isinstance(counts, list) or len(counts) != 5):
            raise ValueError("Fixed neutral clock booking or trial count differs")
        # A section of a dimer oscillation can be inverted once the independent
        # random timer places that whole fixed exposure on its first rising lobe.
        lo = float(multiplier)*(elapsed[0]-1e-12)
        hi = float(multiplier)*(elapsed[1]+1e-12)
        if hi >= pi-1e-12:
            return shots, box, None
        for pair in counts:
            for successes in display.count_vector(pair, 2):
                if successes > shots:
                    raise ValueError("Fixed neutral transfers exceed booked trials")
                p = F(successes, shots)
                lo = max(lo, dimer_angle(max(F(0), p-box))-1e-12)
                hi = min(hi, dimer_angle(min(F(1), p+box))+1e-12)
        if lo > hi or lo <= 0:
            return shots, box, None
        intervals.append((F(floor(lo*10**8), 10**8), F(ceil(hi*10**8), 10**8)))
    return shots, box, intervals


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
    action = np.asarray(action, dtype=np.float64)
    if action.ndim != 1 or action.size == 0 or not np.isfinite(action).all() or np.max(np.abs(action)) > MAX_ACTION:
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
    frequencies = np.array([float(F(n, shots)) for n in counts])
    for lo, hi in intervals:
        begin, end = int((lo*clock[0]) // width), ceil(hi*clock[1]/width)
        # A closed singleton on a mesh boundary belongs to its neighbouring bin.
        if begin == end:
            if begin == 0:
                end += 1
            else:
                begin -= 1
        if end * width > MAX_ACTION:
            raise ValueError("Clock/counts require a larger certified scan domain")
        # |p'(s)| <= 2||L-I|| <= 2, hence probability radius <= width per bin.
        threshold = float(box + width) + PROBABILITY_ERROR
        starts = []
        for offset in range(begin, end, 16384):
            grids = np.arange(offset, min(offset + 16384, end), dtype=np.int64)
            center = (grids + .5)*float(width)
            p = free_probabilities(center)
            fits = (np.abs(p - frequencies) <= threshold).all(axis=1)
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


def signed_regions(candidates):
    """Unite overlapping enclosures and preserve zero or unresolved signs."""
    regions = []
    for low, high in sorted(candidates):
        if regions and low <= regions[-1][1]:
            regions[-1] = (regions[-1][0], max(high, regions[-1][1]))
        else:
            regions.append((low, high))
    if not regions:
        return "incompatible fixed-dwell counts", regions
    if any(low <= 0 <= high for low, high in regions):
        return "compatible with zero gain", regions
    if regions[0][1] < 0 < regions[-1][0]:
        return "gain sign unresolved", regions
    return "bounded", regions


def reconstruct(receipt, label):
    commutator_witness()
    if (receipt["run"] != "level202-r7904" or receipt["manifest_sha256"] != MANIFEST_DIGEST
            or receipt["words_sha256"] != WORD_DIGEST or receipt["source_owners"] != [1557806150, 1557806151]):
        raise ValueError("Different charged preparation, run or booked native words")
    if receipt["relative_electric_energies"] != {
            "balanced": ["0"]*6, "wound": list(map(str, (F(i,2) for i in range(6))))}:
        raise ValueError("The fixed-dwell commutator applies to the booked six-site energies")
    data = receipt["plates"][label]["observations"]
    panels = [data[key] for key in ("weigh", "late", "electric_control")]
    shots, box, clocks = fixed_calibration(receipt)
    for panel in panels:
        totals = display.count_vector(panel["counts"], 6)
        if (tuple(panel["path"]) != display.PATH or any(type(a) is not int for a in panel["path"])
                or type(panel["source"]) is not int or panel["source"] != display.PATH[2]
                or type(panel["clock_event"]) is not int
                or sum(totals) != shots):
            raise ValueError("Mismatched six-site source, path or counts")
        births = panel["counts_by_birth_branch"]
        if (len(births) != 4 or any(len(row) != 6 for row in births)
                or any(type(n) is not int or n < 0 for row in births for n in row)
                or [sum(col) for col in zip(*births)] != panel["counts"]):
            raise ValueError("Address totals disagree with the four recorded births")
    if ([p["clock_event"] for p in panels] != [0,1,1]
            or [p["area"] for p in panels] != ["balanced", "balanced", "wound"]):
        raise ValueError("The cap requires a free and a wound booking with common marked exposure")
    if clocks is None:
        return {"status": "neutral clock unresolved"}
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
        if any(ceil(hi*clocks[idx][1]/width)*width > MAX_ACTION for _, hi in intervals):
            return {"status": "high-gain bound exceeds certified scan domain", "absolute_gain_ceiling": cap}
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
    status, regions = signed_regions(result)
    return {"status": status, "absolute_gain_ceiling": cap,
            "free_range_counts": counts_of_ranges, "signed_gain": regions}


if __name__ == "__main__":
    receipt = json.loads((HERE/"flight.json").read_bytes())
    for plate in receipt["plates"]:
        print(plate, json.dumps(reconstruct(receipt, plate), default=str))
