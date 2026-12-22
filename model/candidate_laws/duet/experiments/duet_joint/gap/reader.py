"""Read all aliases of the lowest paid frequency from the receiver reports."""

import gzip
from hashlib import sha256
import json
from math import asin, pi, sqrt

import numpy as np
from scipy.stats import beta

from . import run

TAIL = 0.01 / 2000
SHA = "be9a0bd44234913c9f1463b7222ae4e7a0739cad0d5e3475ad64d8e5f5dea2c2"


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def limits(k, n):
    if not 0 <= k <= n or n < 1:
        raise ValueError("Invalid trial count")
    return (
        beta.ppf(TAIL, k, n - k + 1) if k else 0,
        beta.isf(TAIL, k + 1, n - k) if k < n else 1,
    )


def invert(books, stops, leak, *, absolute=0):
    if not 0 <= leak < 1 or not 0 <= absolute < 1:
        raise ValueError("Invalid bound")
    intervals = [(0, pi / 2)]
    for n, (plus, minus) in zip(stops, np.asarray(books).sum(axis=0), strict=True):
        low, high = limits(minus, plus + minus)
        if not n:
            if minus:
                raise ValueError("Invalid launch")
            continue
        a = asin(sqrt(max(0, (low - absolute - leak) / (1 - leak))))
        b = asin(sqrt(min(1, (high + absolute) / (1 - leak))))
        keep = []
        for start, end in intervals:
            for j in range(int(n * start / pi), int(n * end / pi) + 1):
                for left, right in ((a, b), (pi - b, pi - a)):
                    lo, hi = max(start, (j * pi + left) / n), min(
                        end, (j * pi + right) / n
                    )
                    if lo <= hi:
                        if keep and lo <= keep[-1][1]:
                            keep[-1] = (keep[-1][0], max(keep[-1][1], hi))
                        else:
                            keep.append((lo, hi))
        if not keep:
            raise ValueError("Unresolved lowest frequency")
        intervals = keep
    return intervals


def compare(rows):
    results = []
    for row, leak in zip(rows, [0.002] * 5 + [0.034] * 5, strict=True):
        branches = invert(row["reports"], run.STOPS, leak)
        results.append([branches[0][0], branches[-1][1]])
    return np.array(results).reshape(2, 5, 2)


def ratios(bands):
    return bands[:, -1, :] / bands[:, 0, ::-1]


def payment(reports):
    """All pairs of distinct source addresses and any payment in [0,32]."""
    angles = invert(reports, run.STOPS, 0.034)
    ends = np.array([angles[0][0], angles[-1][1]])
    return 128 * np.sin(ends / 2) / np.sqrt([0.852, 0.830])


if __name__ == "__main__":
    from .certificate import all_pairs, certify

    all_pairs()
    print([payment(row["reports"]) for row in records()])

    for w in (16, 32):
        for h in run.SITES:
            certify(w, h)
    bands = compare(records())
    print(bands)
    print(ratios(bands))
    print(ratios(2 * np.sin(bands / 2)))
