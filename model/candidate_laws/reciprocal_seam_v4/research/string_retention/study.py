"""Rational lower bounds for the same 279-site preparation at every selected layer."""

from fractions import Fraction as F
from functools import cache
import json
from math import factorial, prod

from ..tie_code import path

N = 9
CELLS = 100
SPAN = 80
PIL, PIU = F("3.14"), F("3.141593")
THETA = PIU / (CELLS + 1)
EX = THETA**2 / 4
BINS = tuple(F(k, 20) for k in range(101, 113))
WIDTHS = (35, 40, 48, 56, 64, 80)
MASS = F(81, 4)


def ab(t):
    return MASS + t * t, MASS + (t - 1) ** 2


def peak_distance2(t):
    """sin²((K−π)/2)."""
    a, b = ab(t)
    return (t * (t - 1) - MASS) ** 2 / (a * b)


def spectral_tail(t):
    """Probability above the right-hand t cut. The K window is one-sided."""
    assert t >= BINS[0]
    x = peak_distance2(t)
    if x <= EX:
        return F(1, 2)
    cot = path.upper_root((1 - x) / x)
    bound = THETA**2 * (cot + cot**3 / 3) / (2 * (CELLS + 1) * PIL * (1 - EX / x) ** 2)
    return min(F(1, 2), bound)


def spans(t, first, limit):
    """PMF through limit, conditional on first parity. Scan each subsequent seat."""
    params = ab(t)
    prev = [F(0)] * (limit + 1)
    prev[1] = F(1)
    for j in range(1, N):
        nxt = [F(0)] * (limit + 1)
        for length in range(j, limit):
            # Last inspected seat is at starting address + length - 1.
            hit = j * (N - j) / params[(first + length - 1) % 2]
            nxt[length + 1] += hit * prev[length]
            prev[length + 1] += (1 - hit) * prev[length]
        prev = nxt
    return prev


@cache
def bad_spans(t):
    law = [spans(t, p, SPAN) for p in range(2)]
    return {w: max(1 - sum(row[: w + 1]) for row in law) for w in WIDTHS}


def loss_factor():
    """Uniform squared angular error divided by peak_distance2 through the last bin."""
    harmonic = sum(F(1, j * j) for j in range(1, N))
    assert harmonic + F(1, 41) < F("1.553")
    # For u=t−1/2 from 0 to 5.1, (u²+d)/(u+√d) is convex.
    d = F(41, 2)
    u = BINS[-1] - F(1, 2)
    r = F("4.52")
    assert r * r < d
    assert d < F("4.53") ** 2
    at5 = ((25 + d) / (5 + r)) ** 2
    assert F("1.553") * max(d, at5) < 36
    # For 5≤u≤5.1 retain the subtraction u²/(u+√d)².
    last = ((u * u + d) / (u + r)) ** 2
    assert F("1.553") * (max(at5, last) - (5 / F("9.53")) ** 2) < 36
    return 36


def sine_sum(x, last):
    return sum(
        (-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(last + 1)
    )


def near_peak():
    """Lower bound for the mass in |K−π|≤0.052 via the finite autocorrelation."""
    delta = F("0.052")
    lo = []
    hi = []
    for j in range(1, CELLS + 1):
        r = F(min(j, CELLS + 1 - j), CELLS + 1)
        lo.append(sine_sum(r * F("3.1415926"), 7))
        hi.append(sine_sum(r * F("3.1415927"), 6))
    assert min(lo) > 0
    value = delta
    for h in range(1, CELLS):
        trig = sine_sum(h * delta, 9)
        a = lo if trig >= 0 else hi
        corr = 2 * sum(x * y for x, y in zip(a, a[h:])) / (CELLS + 1)
        value += 2 * corr * trig / h
    return value / PIU


def both_protected():
    """Either branch is strictly cheaper than any split near the crossing."""
    c = F("0.026")
    r = path.upper_root(F(82))
    upper = 4 * r * (r + 9 * c) / (9 * 82)
    split = 8 * (1 - c) / (9 + path.upper_root(81 - 16 * (1 - c)))
    assert upper < split
    return near_peak()


def retention():
    """All arithmetic through the reported inequalities is integer or rational."""
    epsilon = path.witness(CELLS, SPAN)["lost"]
    err = path.upper_root(epsilon) + path.upper_root(loss_factor() * EX)
    right = spectral_tail(BINS[-1])
    bounds = {}
    for w in WIDTHS:
        far = bad_spans(BINS[0])[w]
        for a, b in zip(BINS, BINS[1:]):
            rise = bad_spans(b)[w] - bad_spans(a)[w]
            assert rise >= 0
            far += rise * spectral_tail(a)
        bounds[w] = 1 - right - (path.upper_root(far) + err) ** 2
    # Whole-swap control, all tags have the same parity at launch.
    a_upper = F(41) + F("9.06") / 2
    assert F("9.06") ** 2 > 82
    d = [j * (N - j) for j in range(1, N)]
    control = prod((a_upper - x) / (82 - x) for x in d) / (1 - epsilon)
    branch = 1 - right - err**2
    return bounds, control, branch, branch - (1 - both_protected()) / 2


def run():
    route, companion = path.path()
    _, window = path.windows(route)
    assert (window["start"], window["end"], window["layers"]) == (88, 366, 86)
    assert len(route) == 456 and 2 * window["layers"] + 2 - SPAN > max(WIDTHS)
    bounds, control, branch, protected = retention()
    return dict(
        first=window["first"],
        last=window["last"],
        companion=companion,
        layers=window["layers"],
        continuous_branch_lower=float(branch),
        below_split_lower=float(protected),
        retention_lower={k: float(v) for k, v in bounds.items()},
        whole_swap_final_upper=float(control),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
