"""Freeze exterior return predictions before comparing the other fifteen books."""

import gzip
from hashlib import sha256
import json

import numpy as np
from scipy.stats import binom

from .execute import ARCHIVE, STOPS, TRIALS
from .recover import P, TAIL, contact, recover
from ...duet_rate.execute import Rate


def paid(prices):
    p = P * np.exp(-prices / 64)
    t = p / 64
    hop = p * np.sqrt(np.sinc(t / np.pi))
    d = np.diag(np.cos(t)) + hop[:, None] * contact() * hop
    vals, q = np.linalg.eigh(d)
    return ((q[5:] ** 2) @ np.cos(np.outer(np.arccos(vals), STOPS))) ** 2


def issue(returns):
    profiles = recover(returns)
    out = []
    for profile in profiles:
        clocks = P * np.exp(-profile / 64)
        residual = profile.astype(float)
        residual[5] -= 1
        if residual[5] < 0:
            raise ValueError("Missing promised spare")
        control = residual.copy()
        control[5:] = residual[5:].mean()
        out.append((profile, clocks, paid(residual), paid(control)))
    return out


def ready_counts(masks):
    faces = Rate(np.ones(20, int)).face_homes
    totals = {}
    for book, face in zip(masks, faces, strict=True):
        raw = bytes.fromhex(book)
        if len(raw) != TRIALS or max(raw) >= 32:
            raise ValueError("Bad face answers")
        for bit, h in enumerate(face):
            totals.setdefault(h, sum((k >> bit) & 1 for k in raw))
    return np.array([totals[i] for i in range(20)])


def count_paid(packets):
    values = []
    for j, (_, hits, _) in enumerate(packets):
        raw = bytes.fromhex(hits)
        if len(raw) != TRIALS or max(raw) >= 40:
            raise ValueError("Incomplete stops")
        values.append(raw.count(bytes([5 + j // len(STOPS)])))
    return np.array(values).reshape(15, len(STOPS))


def misses(k, p):
    return int(
        np.sum(np.minimum(binom.cdf(k, TRIALS, p), binom.sf(k - 1, TRIALS, p)) < TAIL)
    )


def report(path=ARCHIVE):
    data = gzip.decompress(path.read_bytes())
    books = json.loads(data)
    forecasts = [issue(r["returns"]) for r in books]
    rows = []
    for r, choices in zip(books, forecasts, strict=True):
        marks = ready_counts(r["ready"])
        hits = count_paid(r["paid"])
        tests = []
        for profile, clocks, p, control in choices:
            gain = hits * np.log(p / control) + (TRIALS - hits) * (
                np.log1p(-p) - np.log1p(-control)
            )
            tests.append(
                (
                    profile.tolist(),
                    misses(marks, clocks),
                    misses(hits, p),
                    misses(hits, control),
                    float(gain.sum()),
                )
            )
        rows.append(tests)
    return sha256(data).hexdigest(), rows


if __name__ == "__main__":
    print(report())
