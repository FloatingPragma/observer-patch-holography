"""Read the setting and the last answer at 1 on every free cancellation."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from math import comb, log
from pathlib import Path

import numpy as np

from . import arrival, flight, free_question as run

PIN = "9f75cabae689bd06b42c2c154d7ee3b30a6b2a8266b58d1af2ba7514e101118d"
RECEIPT = Path(__file__).with_suffix(".json")
BITS = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])


@cache
def launch():
    out = []
    erased = []
    for itinerary in run.WORDS:
        v = np.array([0, 1], complex)
        q = np.array([0.0, 1.0])
        assert sorted(itinerary) == [4] * 4 + [6] * 3
        for partner in itinerary:
            u = arrival.turn(5 if partner == 4 else 0, -1)
            v = u @ (u @ v)
            f = abs(u) ** 2
            q = f @ (f @ q)
        out.append(v)
        erased.append(q)
    return np.array(out).T, np.array(erased).T


def predict(word):
    v, q = launch()
    for port, s in word:
        u = arrival.turn(port, s)
        v = u @ v
        q = (abs(u) ** 2) @ q
    return abs(v[1]) ** 2, q[1]


def score(row):
    # The receiver sees only the final setting and its own last tag.
    return row[2], int(row[-1] == 4)


def three_symbols(u, v):
    """Rows are the two shared-coin values, columns the three memory symbols."""
    diff = v - u
    assert abs(diff) <= 0.5 + 1e-13
    high = min(u, v) / (1 - abs(diff))
    mix = np.maximum([-2 * diff, 2 * diff], 0.0)
    weights = np.stack([(1 - mix) * (1 - high), (1 - mix) * high, mix], axis=1)
    assert weights.min() >= -1e-13
    # Slots 0 and 1 read 00 and 11. Slot 2 reads 10 or 01 according to the coin.
    recovered = weights[:, 1].mean() + weights[:, 2] / 2
    assert abs(recovered[0] - u) < 1e-13 and abs(recovered[1] - v) < 1e-13
    return weights


@cache
def check_word(prefix):
    pair = np.array([predict([*prefix, (1, s)])[0] for s in (-1, 1)])
    for u, v in pair.T:
        three_symbols(u, v)
    return pair


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    books = json.loads(raw)
    assert len(books) == run.N
    totals = Counter()
    groups = np.zeros((4, 2, 2), int)
    checks = Counter()
    for i, (x, guide, rows, audit) in enumerate(books):
        y, guess = score(rows[-1])
        hit = int(guess == BITS[x, y])
        totals.update(trials=1, correct=hit, guided=len(guide))
        groups[x, y] += (1, guess)
        # Audit the openings and read the trajectory only after scoring.
        assert x == int(np.random.default_rng([run.SEED, i, 0]).integers(4))
        moves = [row for row in guide if flight.OUT[row[4]] == "odd"]
        sites, _, ports = arrival.locations()
        assert [sites[r[1]] for r in moves] == [
            (0, p) for p in run.WORDS[x] for _ in range(2)
        ]
        assert all(ports[r[1]] == (5 if 4 in sites[r[1]] else 0) for r in moves)
        p, q, direct, tag, word, stats = arrival.observe(
            rows, start=0, receiver=1, predictor=predict
        )
        assert word[-1] == (1, 2 * y - 1) and tag == guess
        assert np.max(abs(check_word(tuple(word[:-1]))[y] - p)) < 1e-12
        assert abs(audit - p[x]) < 2e-11
        totals.update(stats)
        totals.update(detours=int(stats["departures"] > 0))
        a, b, c = (float(t[x] if tag else 1 - t[x]) for t in (p, q, direct))
        checks["over_dephasing"] += log(a / b)
        checks["over_direct"] += log(a / c)
        checks["expected_correct"] += float(p[x] if BITS[x, y] else 1 - p[x])
    n, k = totals["trials"], totals["correct"]
    checks["over_one_bit"] = k * log(0.78 / 0.75) + (n - k) * log(0.22 / 0.25)
    checks["passes"] = checks["over_one_bit"] > log(100)
    checks["upper_tail"] = sum(comb(n, j) * 3**j for j in range(k, n + 1)) / 4**n
    return dict(
        pin=PIN,
        totals=dict(totals),
        trials_and_tag4=groups.tolist(),
        checks=dict(checks),
    )


def verify():
    data = collect()
    assert arrival.same(data, json.loads(RECEIPT.read_text()))
    return data


if __name__ == "__main__":
    data = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    assert arrival.same(data, json.loads(RECEIPT.read_text()))
    print(data)
