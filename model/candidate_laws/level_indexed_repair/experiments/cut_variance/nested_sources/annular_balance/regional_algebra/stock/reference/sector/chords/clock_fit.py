"""Exact feasibility of reciprocal travel and stationary clock conversions."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


@dataclass(frozen=True)
class Echo:
    caller: int
    mirror: int
    elapsed: int
    handling: int


def band(shot, error, pair):
    """Linear endpoints for the common round trip, in the pair's clock order."""
    t, m = F(shot.elapsed), F(shot.handling)
    assert t >= 0 and m >= 0 and error >= 0 and shot.caller != shot.mirror
    lower = (max(0, t - error), -(m + error))
    upper = (t + error, -max(0, m - error))
    if shot.caller == pair[1]:
        return lower[::-1], upper[::-1]
    return lower, upper


def fit(shots, error=F(0)):
    """Give positive clock conversions, or None if none exists.

    Each pair can have a different round-trip duration. Every shot on a
    pair must enclose the same duration, including repeats in other drives.
    """
    pairs = {}
    for shot in shots:
        pair = tuple(sorted((shot.caller, shot.mirror)))
        pairs.setdefault(pair, []).append(band(shot, error, pair))
    assert pairs
    bounds = []
    for (i, j), samples in pairs.items():
        lowers, uppers = zip(*samples)
        for lo, hi in product((*lowers, (0, 0)), uppers):
            a, b = (l - h for l, h in zip(lo, hi))
            if a > 0:
                if b >= 0:
                    return None
                bounds.append((j, i, F(-b, a)))
            elif b > 0:
                if a >= 0:
                    return None
                bounds.append((i, j, F(-a, b)))
    rates = {i: F(1) for pair in pairs for i in pair}
    # A product below one on a directed cycle contradicts strictly positive rates.
    for _ in range(len(rates)):
        changed = False
        for origin, dest, factor in bounds:
            limit = factor * rates[origin]
            if rates[dest] > limit:
                rates[dest] = limit
                changed = True
        if not changed:
            break
    else:
        return None
    scale = rates[min(rates)]
    rates = {site: rate / scale for site, rate in rates.items()}
    for (i, j), samples in pairs.items():
        def value(coefficients):
            return coefficients[0] * rates[i] + coefficients[1] * rates[j]
        assert max(F(0), *(value(lo) for lo, hi in samples)) <= min(
            value(hi) for lo, hi in samples
        )
    return rates


def error_bracket(shots):
    """Enclose the least independent per-span allowance within 1/1024 credit."""
    if fit(shots) is not None:
        return F(0), F(0)
    lo = F(0)
    hi = F(max(s.elapsed for s in shots) + max(s.handling for s in shots) + 1)
    while hi - lo > F(1, 1024):
        mid = (lo + hi) / 2
        if fit(shots, mid) is None:
            lo = mid
        else:
            hi = mid
    return lo, hi


def controls():
    stations = [2, 3, 5]  # Local credits per common time unit.
    good = []
    for i in stations:
        for j in stations:
            if i == j:
                continue
            for wait in (0, 2):
                good.append(Echo(i, j, i * (i + j + wait), j * wait))
    assert fit(good) == {i: F(2, i) for i in stations}
    cycle = [Echo(i, j, t, 0) for i, j, t in [
        (1, 2, 8), (2, 1, 4), (2, 3, 8), (3, 2, 4), (3, 1, 8), (1, 3, 4)
    ]]
    assert fit(cycle) is None
    lo, hi = error_bracket(cycle)
    assert lo < F(4, 3) <= hi
    rounded = [Echo(2, 3, 10, 0), Echo(3, 2, 10, 0), Echo(2, 3, 11, 0)]
    assert fit(rounded) is None and fit(rounded, F(1)) is not None
    assert fit([Echo(1, 2, 1, 10), Echo(2, 1, 1, 10)]) is None


if __name__ == "__main__":
    controls()
    print("Unequal clock, mirror delay, inconsistent cycle and rounding controls passed.")
