"""Use the delivered quiet clock answers. The graph solve is independent of repair."""

import gzip
from hashlib import sha256
import json

import numpy as np
from scipy.stats import beta

from . import run
from ..run import layout

SHA = "6d420403818d57bd72e4e6bce0f7a3771d8d2b91eca49f78e82c4d5d4ad5dde6"
TAIL = 0.008 / 600
BLANK = np.exp((np.sqrt(5) - 3) / 32)


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def response():
    _, d, _ = layout()
    demand = np.zeros(20)
    demand[0], demand[6] = -1, 1
    x = np.linalg.solve(d @ d.T + np.ones((20, 20)), demand)
    return x - min(x)


def masks(word, n, h):
    bits = np.frombuffer(bytes.fromhex(word), np.uint8)
    if len(bits) != n or np.any(bits >= 2**h):
        raise ValueError("Missing or invalid clock answer")
    return ((bits[:, None] >> np.arange(h)) & 1).sum(axis=0)


def pairs(books):
    points, counts = [], []
    for i, (a, b) in enumerate(layout()[0].pair.tolist()):
        if {a, b}.isdisjoint((0, 6)):
            word = books[a]["pairs"][str(i)]
            if word != books[b]["pairs"][str(i)]:
                raise ValueError("Unmatched clock answers")
            points.extend((a, b))
            counts.extend(masks(word, run.N, 2))
    return np.array(points), np.array(counts)


def forecast(total):
    """No load readings, source type, posted prices, or individual answers."""
    contacts = np.array(
        [pair for pair in layout()[0].pair.tolist() if {0, 6}.isdisjoint(pair)]
    ).ravel()
    n = len(contacts) * run.N
    if not 0 <= total <= n:
        raise ValueError("Invalid total")
    error = np.sqrt(np.log(8 / 0.002) / (2 * n))
    slope = response()[contacts] / 32
    return [
        w
        for w in range(33)
        if abs(total / n - BLANK * np.exp(-w * slope).mean()) <= error
    ]


def missed(pred, hits, n):
    lo = np.where(hits > 0, beta.ppf(TAIL, hits, n - hits + 1), 0)
    hi = np.where(hits < n, beta.isf(TAIL, hits + 1, n - hits), 1)
    return int(np.count_nonzero((pred < lo) | (pred > hi)))


def audit(books):
    where, hits = pairs(books)
    choices = forecast(hits.sum())
    if len(choices) != 1:
        raise ValueError(f"Unresolved amount {choices}")
    delay = response() * choices[0]
    expected = BLANK * np.exp(-delay / 32)
    difference = delay[where] - delay[where.reshape(-1, 2)[:, ::-1].ravel()]
    edge = BLANK * np.exp(-np.maximum(difference, 0) / 32)
    misses = np.array(
        [missed(pred, hits, run.N) for pred in (expected[where], BLANK, edge)]
    )
    face = np.array([5, 10, 14, 15, 19])
    readings = []
    for i in range(2):
        words = {books[h]["faces"][i] for h in face}
        if len(words) != 1:
            raise ValueError("Inconsistent face")
        counts = masks(words.pop(), run.FACE, 5)
        readings.append(counts)
        for k, pred in enumerate((expected[face] if not i else BLANK, BLANK, BLANK)):
            misses[k] += missed(pred, counts, run.FACE)
    return choices[0], misses, readings


if __name__ == "__main__":
    for row in records():
        print(audit(row["books"]), row["changes"])
