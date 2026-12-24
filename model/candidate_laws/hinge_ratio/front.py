"""An independent first-arrival prediction from a single prepared path."""

from itertools import product
from flint import fmpq as Q
import numpy as np
from .patch_read import calibrate, decode, separation


def forecast(s, path, first_two, error, constant):
    def lane(i, j):
        return int(np.flatnonzero(s.across[i] == j)[0])

    def first(i, j):
        x = first_two[0, i, 0, lane(i, j)]
        if abs(abs(x) - 2) > error or error >= 2:
            raise ValueError("Unresolved first sign")
        return 2 if x > 0 else -2

    carrier = [Q(1), Q(1, 5), Q(23, 25), Q(71, 125)]
    while len(carrier) < len(path):
        carrier.append(Q(46, 25) * carrier[-2] - carrier[-4])
    delta = Q(-2 * first(path[-2], path[-1]))
    bound = Q(0)
    for t in range(1, len(path) - 1):
        home, before, after = path[-t - 1], path[-t], path[-t - 2]
        if t == 1:
            x = [Q(first(home, j)) for j in s.across[home]]
        else:
            x = calibrate(first_two[:, home, 0], error, t)[-1]
        a = sum(first(home, j) for j in s.across[home]) // 2
        m = 2 * carrier[t] * (a if t % 2 else 1)
        w = x[lane(home, before)]
        weight = Q(1) if constant else 1 + delta * (2 * w + delta) / 20
        out = (
            2 * (sum(x) + delta + weight * (5 * m - sum(x))) / (3 + 2 * weight * weight)
        )
        delta = (first(after, home) // 2) * (out - 2 * m)
        if not constant:
            unit = 1 << 128
            delta = Q(int((delta * unit + Q(1, 2)).floor()), unit)
            bound = Q(5, 2) * bound + Q(1, 2 * unit)
    return delta, bound


def finite(waves, reading, error):
    gain = Q(7, 5)
    failed = []
    disputed = []
    for bits in range(57):
        unit = 1 << bits
        options = []
        for x in reading:
            lo, hi = (
                int(((x + side * error) * gain * unit + Q(1, 2)).floor())
                for side in (-1, 1)
            )
            if hi - lo > 1:
                raise ValueError("Execution wider than a detector bin")
            options.append([Q(i, unit) for i in range(lo, hi + 1)])
        if any(len(o) > 1 for o in options):
            disputed.append(bits)
        winners = set()
        half = Q(1, 2 * unit)
        for data in product(*options):
            hits = decode(waves, data, half)
            if len(hits) != 1 or separation(data, half) <= 0:
                failed.append(bits)
                break
            winners.add(tuple(hits[0]))
        else:
            if len(winners) != 1:
                failed.append(bits)
    return dict(
        first=max(failed, default=-1) + 1 if 56 not in failed else None,
        ambiguous=disputed,
    )
