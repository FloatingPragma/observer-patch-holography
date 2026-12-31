"""Finite sensitivity of a common continuous-time interpretation of the four lines."""

from fractions import Fraction as F
from itertools import pairwise
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

rates = run_path(str(Path(__file__).with_name("branches.py")))["rates"]


def lines(d):
    x, a = rates(d, False)
    y, b = rates(d, True)
    return a, b, x, y


def closest(frequencies, start=F(1, 2), stop=500):
    """Minimize the squared distance to integer cycles using rational breakpoints."""
    assert 0 < start < stop and min(frequencies) > 0
    cuts = {start, F(stop)}
    for f in frequencies:
        for i in range(int(f*stop)+1):
            t = F(2*i+1, 2)/f
            if start < t < stop:
                cuts.add(t)
    best = None
    scale = sum(f*f for f in frequencies)
    for left, right in pairwise(sorted(cuts)):
        turns = tuple(round(f*(left+right)/2) for f in frequencies)
        t = sum(k*f for k, f in zip(turns, frequencies))/scale
        t = max(left, min(right, t))
        value = sum((t*f-k)**2 for k, f in zip(turns, frequencies))
        if best is None or value < best[0]:
            best = value, t, turns
    return best


def sensitivity(frequencies):
    common = lcm(*(x.denominator for x in frequencies))
    divisor = gcd(*(int(x*common) for x in frequencies))
    return F(common, divisor), closest(frequencies)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    f = lines(5)
    for pair in (f[:2], f[2:], f):
        print(pair, sensitivity(pair))
