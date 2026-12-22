"""Use only local return counts at 0 to predict a different instrument at 13."""

import gzip
from hashlib import sha256
import json
from math import sqrt

import numpy as np
from scipy.stats import binom

from .echoes import ARCHIVE, CHECK, FIRST, SECOND, SURVEY, distances, layout

CLASSES = ((0, None),) + tuple((w, r) for w in range(1, 33) for r in range(6))


def forecast(home, target, w, price, stops):
    """Solve the projected recurrence independently of the slot code."""
    spare = np.zeros(20)
    spare[home] = 1 - price
    spare[target] += w
    p = np.exp((sqrt(5) - 3) / 32 - spare / 64)
    theta = p * price / 64
    hop = p * np.sqrt(np.sinc(theta / np.pi))
    contact = -np.eye(20)
    for i, adj in enumerate(layout()[0]):
        contact[i, adj] = 1 / 3
    d = np.diag(np.cos(theta)) + hop[:, None] * contact * hop
    vals, q = np.linalg.eigh(d)
    if max(abs(vals)) > 1 + 1e-12:
        raise ValueError("Invalid frequencies")
    if price == 0:
        # The constant divided by p is an exact eigenvector at one.
        if abs(vals[-1] - 1) > 1e-12:
            raise ValueError("Missing neutral mode")
        vals[-1] = 1
    turns = np.arccos(np.clip(vals, -1, 1))
    return (np.cos(np.outer(stops, turns)) @ (q[home] ** 2)) ** 2


def models(home, price, stops):
    examples = {d: i for i, d in distances(0).items()}
    return np.array(
        [forecast(home, examples[r or 0], w, price, stops) for w, r in CLASSES]
    )


def scores(p, k, n):
    if np.any((k < 0) | (k > n)):
        raise ValueError("Bad return count")
    return (k * np.log(p) + (n - k) * np.log1p(-p)).sum(axis=1)


def identify(k, reference):
    likelihood = scores(reference, k, FIRST)
    return np.flatnonzero(likelihood == likelihood.max()).tolist()


def separation(reference):
    # Bound the probability any wrong class ties or wins for any one source.
    i, j = np.triu_indices(len(reference), 1)
    a, b = reference[i], reference[j]
    affinity = np.sqrt(a * b) + np.sqrt((1 - a) * (1 - b))
    loss = -np.log(affinity).sum(axis=1)
    bound = np.zeros(len(reference))
    for ids in (i, j):
        np.add.at(bound, ids, np.exp(-FIRST * loss))
    return float(loss.min()), float(bound.max())


def hits(hex_data, n, m):
    bits = np.frombuffer(bytes.fromhex(hex_data), dtype=np.uint8).reshape(m, n)
    if bits.max() > 1:
        raise ValueError("Unknown reply")
    return bits.sum(axis=1).astype(int)


def report(path=ARCHIVE):
    raw = gzip.decompress(path.read_bytes())
    all_books = json.loads(raw)
    if len(all_books) != 33:
        raise ValueError("Missing run")
    reference = models(0, 0, SURVEY)
    holdout = models(13, 1, CHECK)
    issued = []
    for books in all_books:
        proposed = identify(hits(books[0]["local"], FIRST, len(SURVEY)), reference)
        if len(proposed) != 1:
            raise ValueError(f"Tied classes {proposed}")
        issued.append(proposed[0])
    # All predictions fixed. Open the comparison at 13, then the payment.
    tail = 0.01 / (2 * len(issued) * len(CHECK))
    rows = []
    for i, books in zip(issued, all_books, strict=True):
        k = hits(books[13]["local"], SECOND, len(CHECK))
        p = holdout[i]
        lower = binom.cdf(k, SECOND, p)
        upper = binom.sf(k - 1, SECOND, p)
        missed = int(np.sum(np.minimum(lower, upper) < tail))
        gain = scores(holdout[[i, 0]], k, SECOND)
        w = books[5]["debit"]
        (home,) = [h for h, b in enumerate(books) if "deposit" in b]
        truth = w, distances(0)[home] if w else None
        rows.append((CLASSES[i], truth, home, missed, float(gain[0] - gain[1])))
    return sha256(raw).hexdigest(), separation(reference), rows


if __name__ == "__main__":
    digest, bound, rows = report()
    print(digest, bound)
    for row in rows:
        print(*row)
    print(
        "correct",
        sum(i == truth for i, truth, *_ in rows),
        "missed",
        sum(row[-2] for row in rows),
        "gain",
        sum(row[-1] for row in rows),
    )
