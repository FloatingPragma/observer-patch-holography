"""What period changes survive reciprocal relay timing with freely set clock origins?"""
from fractions import Fraction
from itertools import permutations
import json
from math import comb, ceil, floor

import numpy as np

from . import charged_flight as cf, clock, relay_range, round_trip, return_redshift


def edge(epochs, lags, sign, i, j):
    """Exponents in the lower bound on u[j]/u[i], z = exp(-|HP|/2)."""
    a, b = 2*sign*epochs[i], 2*sign*epochs[j]
    h = 2*sign*lags[i][j]
    return (a, b+h+1), (b, a+h-1)


def polynomial(epochs, lags, sign, route):
    """The lower-bound product exceeds one exactly when this polynomial is positive."""
    top = bottom = [0]
    for i, j in zip(route, route[1:]+route[:1], strict=True):
        a, b = edge(epochs, lags, sign, i, j)
        top = [x+y for x in top for y in a]
        bottom = [x+y for x in bottom for y in b]
    lo = min(top+bottom)
    p = [0]*(max(top+bottom)-lo+1)
    for i, j in zip(top, bottom, strict=True):
        p[i-lo] += 1
        p[j-lo] -= 1
    return p


def variations(p):
    """Signs after substituting z=t/(1+t) and clearing the positive denominator."""
    q = [0]*len(p)
    for i, value in enumerate(p):
        if value:
            for j in range(i, len(p)):
                q[j] += value*comb(len(p)-1-i, j-i)
    signs = [1 if a > 0 else -1 for a in q if a]
    return [s for k, s in enumerate(signs) if not k or signs[k-1] != s]


def evaluate(p, z):
    """Sign of the numerator at a positive rational point."""
    a, b = z.numerator, z.denominator
    total, power = 0, 1
    for v in reversed(p):
        total = a*total+power*v
        power *= b
    return total


def isolate(p, bits=42):
    """Given the one-variation pattern, bracket its unique positive interior root."""
    if variations(p) != [1, -1]:
        raise ArithmeticError("need a positive-to-negative crossing")
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(bits):
        z = (lo+hi)/2
        if evaluate(p, z) > 0:
            lo = z
        else:
            hi = z
    return lo, hi


def rate_interval(lo, hi):
    """Outward millionths for -2 log z via the positive series of 4 atanh(w)."""
    def series(z):
        w = (1-z)/(1+z)
        lower = 4*sum(w**k/k for k in range(1, 16, 2))
        return lower, lower+4*w**17/(17*(1-w*w))
    return [floor(10**6*series(hi)[0]), ceil(10**6*series(lo)[1])]


def certificate(epochs, lags, sign):
    """Find a ruling cycle and verify all reciprocal constraints at the inner endpoint."""
    if sign not in (-1, 1) or len(epochs) != 4:
        raise ValueError("use four stations and a direction of change")
    cycles = {}
    for size in (3, 4):
        for route in permutations(range(4), size):
            if route[0] == min(route):
                cycles[route] = polynomial(epochs, lags, sign, route)
    (lo, hi), route = max((isolate(p), route) for route, p in cycles.items()
                          if variations(p) == [1, -1])
    if evaluate(cycles[route], lo) <= 0 or any(evaluate(p, hi) > 0 for p in cycles.values()):
        raise ArithmeticError("unverified offset limit")
    return dict(cycle=list(route), degree=len(cycles[route])-1,
                z=[str(lo), str(hi)], millionths=rate_interval(lo, hi))


def panel(key):
    info, tape, signs = cf.delivery(key)
    diff = tape["lo"]-tape["hi"]
    _, p = round_trip.prepare(info, diff)
    if p is None:
        return None
    _, d, dates = relay_range.table(p)
    limits = {name:certificate(dates.tolist(), d.tolist(), sign)
              for name, sign in (("expansion", 1), ("contraction", -1))}
    homes = np.r_[p["home"], p["mesh"].pair[p["edges"], 0]]
    signals = clock.design(info, diff[:clock.STOP], signs[:clock.STOP])
    tracks, _ = cf.traces(info, signs)
    tracks = tracks[:len(signals)]
    if not np.array_equal(tracks['end'], signals['receiver']) or not np.array_equal(
            tracks['age'], signals['age']):
        raise ValueError('inconsistent clock assignment')
    origin = tracks['origin']
    select = (signals["write"] <= round_trip.END) & np.isin(origin, homes)
    return dict(homes=homes.tolist(), dates=dates.tolist(), lags=d.tolist(), **limits), (
        signals[select], origin[select])


def report():
    evidence, raw = {}, []
    for key in cf.bookings():
        item = panel(key)
        if item is not None:
            evidence[key], pair = item
            raw.append(pair)
    data = np.concatenate([r for r, _ in raw])
    base = clock.LOW
    nominal = clock.chance(data, base, base*clock.RHO)
    stats = {}
    for name in ("expansion", "contraction"):
        caps, selected = [], []
        for (r, homes), limits in zip(raw, evidence.values(), strict=True):
            # log(3)/(2*pi) < .175, using log(3) < 1.099 and pi > 3.14.
            cap = limits[name]["millionths"][1]*.175/10**6
            caps.extend([cap]*len(r))
            selected.extend(homes != limits["homes"][0])
        count = 512
        lo, hi = return_redshift.envelope(data, count)
        end = np.floor(count*np.array(caps)/(3.14/6)).astype(int)
        if end.max() >= count:
            raise ValueError('clock cap outside the tested interval')
        idx = np.arange(len(data))
        upper = np.where(data["plus"], hi[idx, end], 1-lo[idx, end])
        gains = np.log(nominal/upper)
        stats[name] = dict(total=float(gains.sum()), relays=float(gains[selected].sum()),
                           count=len(data), relay_count=int(sum(selected)), max_angle=max(caps))
    return dict(histories=evidence, scores=stats)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
