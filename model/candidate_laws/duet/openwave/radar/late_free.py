"""Predict a late clock comparison conditional on free motion prefixes."""

import gzip
from hashlib import sha256
import json

import numpy as np

from . import after_pair, conjugate_check, conjugates, fresh, registration

# A bound per complete joint tag cell. The original check tests all four models.
EPS = 1e-8


def contrast(table):
    # Rows are the conditional laws of the two late labels TT, TD, DT, DD.
    k = np.array([0.5, 1.0])
    probs = np.stack(
        [
            after_pair.channel(table[i, j].reshape(2, 2), k).ravel()
            for i, j in [(0, 1), (1, 0), (0, 0), (1, 1)]
        ]
    )
    p, q, u, v = probs
    # Remove changes within either convention before taking the contrast.
    nuisance = np.stack([p - q, u - v], axis=1)
    diff = p - u
    axis = diff - nuisance @ np.linalg.lstsq(nuisance, diff, rcond=1e-10)[0]
    spread = np.ptp(axis)
    if spread < 1e-7:
        return [0.0] * 4, 0.0
    score = (axis - axis.min()) / spread
    a, b, c, d = probs @ score
    low = min(a, b)
    high = max(c, d)
    # Check the delivered score directly. No bound on solver condition
    # or belief about which assignment is more likely is used below.
    if low <= high:
        return [0.0] * 4, 0.0
    score -= (low + high) / 2
    assert np.ptp(score) < 1 + 1e-12 and np.max(abs(score)) <= 1
    gap = (low - high) / 2
    actual = probs @ score
    assert min(actual[:2]) > gap - 1e-12 and max(actual[2:]) < -gap + 1e-12
    return score.tolist(), float(gap)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cal = registration.frame()
    types = conjugates.dictionary(cal)
    data = gzip.decompress(fresh.OUT.read_bytes())
    assert sha256(data).hexdigest() == conjugate_check.DIGEST
    scores = []
    gaps = []
    for _, rows, _ in json.loads(data):
        prefix, _ = conjugates.redact(rows)
        table, _ = conjugates.models(prefix, types, cal)
        score, gap = contrast(table)
        scores.append(score)
        gaps.append(gap)
    assert len(scores) == 192
    # Error for either call and all four tag cells. Scores have range at most one.
    loss = 2 * 0.0004 + 4 * EPS + 1e-10
    return dict(
        count=len(scores),
        nonzero=sum(g > 0 for g in gaps),
        separated=sum(g > loss for g in gaps),
        ideal=float(np.mean(gaps)),
        lower=float(np.mean(gaps) - loss),
        scores=scores,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
