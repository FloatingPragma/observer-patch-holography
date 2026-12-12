"""Weigh the unselected catalogue packet without using the commanded phases."""
import json
from math import isfinite

import numpy as np

from ..catalogue_balance import impulse

TRIALS = 2**33
RADIUS = 2**-15
WORDS = (0, 3, -3, 5, -5)


def margins(records):
    """Minimum work rise and minimum of the three velocity separations."""
    _, (a, x), (b, z), (c, y), (d, t) = (records[n] for n in WORDS)
    return min(c-a, d-b), min(x-y, t-z, y-t)


def inertia(records, n):
    """Enclose 2 K / (K² + v²) from work and mirrored current counters."""
    if n <= 0:
        raise ValueError("use a nonzero pulse pair")
    a, x = records[n]
    b, y = records[-n]
    work = (a+b)/2-records[0][0]
    speed = abs(x-y)/2
    # Two odd rates per energy, two quadratures and half the B flag per speed.
    lo, hi = work-4*RADIUS, work+4*RADIUS
    slow, fast = max(0., speed-2.5*RADIUS), speed+2.5*RADIUS
    if lo <= 0:
        return None
    # At fixed speed the maximum occurs at K = |v| if in the work interval.
    peak = min(max(slow, lo), hi)
    return (min(2*k/(k*k+fast*fast) for k in (lo, hi)),
            2*peak/(peak*peak+slow*slow))


def decode(counts):
    if counts.keys() != set(WORDS):
        raise ValueError("incomplete or unexpected pulse set")
    records = {}
    for n, bins in counts.items():
        if len(bins) != 5 or any(type(k) is not int or not 0 <= k <= TRIALS for k in bins):
            raise ValueError("invalid binary counter")
        ab, bc, left, right, middle = bins
        records[n] = ((ab+bc)/TRIALS, (left+right-(TRIALS+middle)/2)/TRIALS)
    return records


def measure(readings, rng):
    counts = {}
    for n in WORDS:
        row = readings[str(n)]
        rates = row['odd']+row['plus_i']+[row['occupied'][1]]
        if not all(isfinite(f) and -1e-13 <= f <= 1+1e-13 for f in rates):
            raise ValueError("invalid receiver probability")
        counts[n] = rng.binomial(TRIALS, np.clip(rates, 0., 1.)).tolist()
    records = decode(counts)
    work, speed = margins(records)
    return dict(counts=counts, work_floor=work-4*RADIUS, velocity_floor=speed-5*RADIUS,
                inertia=[inertia(records, n) for n in (3, 5)])


def acquire():
    rng = np.random.default_rng(79044661257997)
    return {p['load']: {name: measure(arm['readings'], rng)
                        for name, arm in p['arms'].items()}
            for p in impulse.acquire()['preparations']}


if __name__ == '__main__':
    print(json.dumps(acquire(), indent=2, allow_nan=False))
