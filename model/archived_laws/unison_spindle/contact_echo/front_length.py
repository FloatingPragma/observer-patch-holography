"""A test of straight travel allowing each station its own constant clock rate."""

from itertools import combinations, permutations
from pathlib import Path

import numpy as np


STATIONS = (32, 257, 259, 420)
BOUNDS = ((20, 53), (35, 66), (40, 82), (22, 62))
WEIGHTS = Path(__file__).with_name('front_weights.txt')


def inequalities(delays):
    """Columns are four periods, four send offsets, four receive offsets and six distances."""
    if (delays.shape != (4, 4) or np.any(delays != delays.astype(int))
            or not np.array_equal(delays, delays.T) or delays.min() < 0):
        raise ValueError('expected reciprocal delays')
    unit = np.eye(18, dtype=int).astype(object)
    period, send, receive = unit[:4], unit[4:8], unit[8:12]
    d = np.zeros((4, 4, len(unit)), dtype=object)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        d[i, j] = d[j, i] = unit[12+k]
    rows = list(send+receive)
    for i, j in permutations(range(4), 2):
        r = int(delays[i, j])
        arrival = d[i, j]+send[i]+receive[j]
        rows.extend((arrival-(r-1)*period[j], r*period[j]-arrival))
    for i, j, k in permutations(range(4), 3):
        if i < k:
            rows.append(d[i, j]+d[j, k]-d[i, k])
    return np.array(rows, dtype=object), d


def check(delays, path=WEIGHTS):
    """Check positive combinations of linear constraints with exact integers."""
    rows, d = inequalities(delays)
    # Opposite contacts must have positive total distance. Otherwise
    # arrivals at B require send A > send C, arrivals at D the reverse.
    if not (delays[0, 1]-1 > delays[2, 1] and delays[2, 3]-1 > delays[0, 3]):
        raise ValueError('need a positive diagonal sum')
    diagonal = d[0, 1]+d[2, 3]
    sides = [d[i, j] for i in [0, 1] for j in [2, 3]]
    # Let the sum of diagonals be 16s. Each target is obj >= minimum*s/10.
    targets = []
    for side, (lo, hi) in zip(sides, BOUNDS, strict=True):
        targets.extend(((side, lo), (-side, -hi)))
    total = sum((lo+hi)*side for (lo, hi), side in zip(BOUNDS, sides, strict=True))
    targets.append((-total, -20710))
    lines = path.read_text(encoding='ascii').splitlines()
    for (obj, minimum), line in zip(targets, lines, strict=True):
        divisor, *coeff = map(int, line.split())
        if divisor <= 0 or len(coeff) != len(rows) or min(coeff) < 0:
            raise ValueError('invalid weights')
        difference = divisor*obj-np.array(coeff, dtype=object)@rows
        k = difference[12]  # coefficient of the first diagonal
        if not np.array_equal(difference, k*diagonal) or 160*k < minimum*divisor:
            raise ValueError('unproved linear inequality')
    # (10x-lo*s)(hi*s-10x) >= 0 bounds each squared side.
    ceiling = 20710-sum(lo*hi for lo, hi in BOUNDS)
    if ceiling >= 12800:
        raise ValueError('four point test unresolved')
    return dict(max_side_sum_times_100=ceiling, min_diagonal_sum_times_100=12800)
