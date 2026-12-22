"""Recover the full compatible turn set with no use of the circuit setting."""

import gzip
from hashlib import sha256
import json
from math import acos, pi
from pathlib import Path

import numpy as np
from scipy.stats import beta

TAIL = 0.01 / 2000
SHA = "088d4da8b1512d56a9cb2fb3746f594e8d1c82f00aca961ba0d42838f2507f18"


def cosine(plus, minus, n):
    if min(plus, minus) < 0 or plus + minus > n or n < 1:
        raise ValueError("Invalid comparison")

    def limits(k):
        lo = beta.ppf(TAIL, k, n - k + 1) if k else 0
        hi = beta.isf(TAIL, k + 1, n - k) if k < n else 1
        return lo, hi

    a, b = limits(plus)
    c, d = limits(minus)
    # The evolved signal can project on the local reference even though
    # its global overlap is zero. Only the difference cancels this term.
    return a - d, b - c


def invert(reports, stops):
    counts = np.asarray(reports).sum(axis=0)
    intervals = [(0, pi)]
    for stop, (plus, minus, other) in zip(stops, counts, strict=True):
        low, high = cosine(plus, minus, plus + minus + other)
        if not stop:
            if high < 1:
                raise ValueError("Failed initial reference")
            continue
        a, b = acos(high), acos(low)
        keep = []
        for start, end in intervals:
            for j in range(int(start * stop / pi), int(end * stop / pi) + 1):
                u, v = (a, b) if j % 2 == 0 else (pi - b, pi - a)
                lo = max(start, (j * pi + u) / stop)
                hi = min(end, (j * pi + v) / stop)
                if lo <= hi:
                    if keep and lo <= keep[-1][1]:
                        keep[-1] = (keep[-1][0], max(hi, keep[-1][1]))
                    else:
                        keep.append((lo, hi))
        if not keep:
            raise ValueError("Incompatible stops")
        intervals = keep
    return intervals


def ratios(rows, stops):
    results = {}
    for row in rows:
        key = tuple(row["setting"])
        result = invert(row["reports"], stops)
        results[key] = (result[0][0], result[-1][1])
    intervals = np.zeros((2, 2, 2, 2))
    for k in range(2):
        for rev in range(2):
            low, high = results[k, 0, rev]
            if low <= 0:
                raise ValueError("No reference rate")
            for mode in (1, 2):
                a, b = results[k, mode, rev]
                intervals[k, rev, mode - 1] = (a / high, b / low)
    return intervals


def records():
    raw = gzip.decompress(Path(__file__).with_name("beats.gz").read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


if __name__ == "__main__":
    from .run import STOPS

    print(ratios(records(), STOPS))
