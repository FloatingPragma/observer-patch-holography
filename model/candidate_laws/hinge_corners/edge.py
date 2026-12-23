"""An external reader for the lowest possible contrast frequency."""

import json
from math import gcd, lcm, isqrt
from fractions import Fraction
import numpy as np
from flint import fmpq as Q

from .kernel import contacts, release
from .read import calibrate, recover


def weights(s, first):
    """Sparse homogeneous system for two components per home. Third is minus their sum."""
    peer, corner, _ = contacts(s, False)
    signs = np.sign(first)
    for h in range(s.n_homes):
        for i in range(2):
            row = {}
            for k in range(3):
                g, j, a = int(peer[h, i, k]), int(corner[h, i, k]), int(signs[h, i, k])
                if j == 2:
                    row[2 * g] = row[2 * g + 1] = -a
                else:
                    row[2 * g + j] = a
            yield row


def null_vectors(rows, size):
    """Pivot in home order and discard exact zeros. Normalize each output to integers."""
    pivots = {}
    for row in rows:
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = row
                break
            ref = pivots[i]
            u, v = row[i], ref[i]
            row = {j: v * x for j, x in row.items()}
            for j, x in ref.items():
                row[j] = row.get(j, 0) - u * x
            common = gcd(*row.values())
            row = {j: x // common for j, x in row.items() if x}
    for free in range(size):
        if free in pivots:
            continue
        x = [Q(0)] * size
        x[free] = Q(1)
        for i in range(free - 1, -1, -1):
            if i in pivots:
                row = pivots[i]
                x[i] = -sum(a * x[j] for j, a in row.items()) / row[i]
        scale = lcm(*(int(y.denominator) for y in x))
        yield [int(y * scale) for y in x]


def detectors(s, first):
    peer, corner, _ = contacts(s, False)
    for column in null_vectors(weights(s, first), 2 * s.n_homes):
        w = np.array(
            [(a, b, -a - b) for a, b in zip(column[::2], column[1::2], strict=True)],
            dtype=object,
        )
        if np.any((np.sign(first) * w[peer[:, :, :3], corner[:, :, :3]]).sum(axis=2)):
            raise ValueError("Nonzero detector response to the external sum")
        yield w


def fit_even(first):
    """Determine both raw coefficients. No gain or frequency argument."""
    a, b, c, d = first
    det = b * b - a * c
    if not det:
        raise ValueError("Underdetermined frequency")
    return Fraction(c * b - a * d, det), Fraction(b * d - c * c, det)


def check(series, rule, train):
    a, b = rule
    x = list(series[:train])
    for _ in range(train, len(series)):
        x.append(a * x[-1] + b * x[-2])
    return sum(u == v for u, v in zip(x[train:], series[train:], strict=True))


def measure(level):
    seed = 14130244 + level
    s, books, digest = release(level, seed, 33)
    z = recover(s, books, False)
    odd_hits = even_hits = blank = silent = odd_only = 0
    series_list = []
    support = []
    rules = set()
    sample = None
    for w in detectors(s, books[0]):
        support.append(int(np.count_nonzero(np.any(w, axis=1))))
        series = (z.reshape(32, -1) @ w.ravel()).tolist()
        series_list.append(series)
        even = series[1::2]
        if not any(even[:4]):
            if any(series[::2][:2]):
                odd_only += 1
            else:
                silent += 1
            continue
        fit = fit_even(even[:4])
        rules.add(fit)
        if sample is None:
            sample = even[:4]
    if series_list and len(rules) != 1:
        raise ValueError("No single identifiable frequency")
    for series in series_list:
        fit = next(iter(rules))
        even, odd = series[1::2], series[::2]
        even_hits += check(even, fit, 4)
        odd_hits += check(odd, fit, 2)
        b = fit[1]
        gain = isqrt(int(-b))
        if gain**2 != -b:
            raise ValueError("Not a square gain")
        blank += check(even, (2 * gain, b), 4)
    return dict(
        level=level,
        seed=seed,
        gain=calibrate(s, books[:2], False),
        support=[min(support), max(support)] if support else [],
        sha256=digest,
        dimension=len(series_list),
        silent=silent,
        odd_only=odd_only,
        rules=[[str(a), str(b)] for a, b in sorted(rules)],
        sample=sample,
        even_hits=even_hits,
        odd_hits=odd_hits,
        zero_even_hits=blank,
    )


if __name__ == "__main__":
    print(json.dumps([measure(i) for i in range(4)], indent=2))
