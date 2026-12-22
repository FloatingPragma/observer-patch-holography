"""Infer a direction using face answers before looking at any departure."""

from collections import Counter
import gzip
from hashlib import sha256
import json

import numpy as np
from scipy.stats import beta, binomtest

from . import motion
from ..run import layout

SHA = "1923eab022f905bbf5be2f57d024fd5fffc5c9e54cc31a27d4176061b39944e9"
TAIL = 0.01 / 24


def records():
    raw = gzip.decompress(motion.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    data = json.loads(raw)
    if len(data) != sum(motion.SIZE):
        raise ValueError("Missing trials")
    return [
        data[i : i + n]
        for i, n in zip(np.cumsum((0, *motion.SIZE[:-1])), motion.SIZE, strict=True)
    ]


def bounds(hits, n):
    if not 0 <= hits <= n or n == 0:
        raise ValueError("Invalid counts")
    return np.array(
        [
            beta.ppf(TAIL, hits, n - hits + 1) if hits else 0,
            beta.isf(TAIL, hits + 1, n - hits) if hits < n else 1,
        ]
    )


def forecast(words):
    """Read the face in increasing address order. Endpoints of the payment are masked."""
    votes = np.zeros(2, int)
    for word in words:
        signals = np.frombuffer(bytes.fromhex(word), np.uint8)
        if len(signals) != motion.METER or np.any(signals >= 32):
            raise ValueError("Bad face word")
        votes += [int(((signals >> k) & 1).sum()) for k in (1, 4)]
    n = motion.METER * len(words)
    left, right = [bounds(v, n) for v in votes]
    if min(left + right[::-1]) == 0:
        raise ValueError("No direction resolved")
    return votes, right / (right + left[::-1])


def counts(endings):
    mesh = layout()[0]
    table = Counter()
    for edge, out in endings:
        if not 0 <= edge < len(mesh.pair):
            raise ValueError("Invalid contact")
        if out == "odd" and edge in (5, 21):
            a, b = mesh.pair[edge]
            table[int(b if a == 5 else a)] += 1
        elif (out == "strict" and edge == 8) or out == "transferred":
            table[out] += 1
        else:
            raise ValueError("Unexpected change")
    return table, bounds(table[15], table[15] + table[1])


def slower_test(tables):
    a, b = tables[:2]
    slow = a[15] + b[1]
    n = slow + a[1] + b[15]
    return slow, n, binomtest(slow, n, p=0.5, alternative="less").pvalue


if __name__ == "__main__":
    tables = []
    for group in records():
        print(forecast([row[0] for row in group]))
        table, actual = counts([row[1:3] for row in group])
        print(table, actual)
        tables.append(table)
    print(slower_test(tables))
