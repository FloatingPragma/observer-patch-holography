"""Infer a range of payments without knowing which route ran."""

import gzip
from hashlib import sha256
import json
from math import ceil, exp, floor, pi, sin, sqrt

from scipy.stats import binom

from ...openwave.energy_clock.prepare import graph
from .drain import ARCHIVE, EXTRA, FOLLOWUP, STOPS, TRIES

EDGE = graph()[0].pair.tolist().index([1, 5])
P = exp((sqrt(5) - 3) / 32)
LOW = P * exp(-2 / 64)


def bounds(w, n):
    left, right = n * LOW * w / 64, n * P * w / 64
    possible = [sin(left) ** 2, sin(right) ** 2]
    possible.extend(
        j % 2 for j in range(ceil(2 * left / pi), floor(2 * right / pi) + 1)
    )
    return max(0.0, min(possible) - 0.002), min(1.0, max(possible) + 0.002)


def infer(counts, stops=STOPS):
    tail = 0.01 / (2 * 4 * len(stops))
    keep = set(range(19))
    for k, n in zip(counts, stops, strict=True):
        if not 0 <= k <= TRIES:
            raise ValueError("Invalid count")
        for w in tuple(keep):
            lo, hi = bounds(w, n)
            if binom.cdf(k, TRIES, lo) < tail or binom.sf(k - 1, TRIES, hi) < tail:
                keep.remove(w)
    return sorted(keep)


def check(packets):
    """Only payment decisions at 5 and published signs enter the audit."""
    if len(packets) != TRIES:
        raise ValueError("Missing trials")
    amounts = set()
    for start, hit, rows in packets:
        if not 0 <= hit < 40 or start < 0 or start >= len(rows):
            raise ValueError("Bad packet")
        outcomes = []
        for kind, index, choice, outcome, _ in rows[start:]:
            if (kind, index, choice) != ("reserve", EDGE, 0):
                raise ValueError("Unexpected payment")
            if outcome != "waiting":
                outcomes.append(outcome)
        if outcomes != ["transferred"] * (len(outcomes) - 1) + ["empty_reserve"]:
            raise ValueError("Incomplete collection")
        amounts.add(len(outcomes) - 1)
    return amounts


def report(path=ARCHIVE, extra=EXTRA):
    raw = gzip.decompress(path.read_bytes())
    records = json.loads(raw)
    added = gzip.decompress(extra.read_bytes())
    fresh = json.loads(added)
    if len(records) != 4 * len(STOPS) or len(fresh) != 4:
        raise ValueError("Wrong number of panels")
    rows = []
    for i in range(0, len(records), len(STOPS)):
        panels = records[i : i + len(STOPS)]
        hits = [k for k, _ in panels]
        prediction = infer(hits)
        panels.append(fresh[i // len(STOPS)])
        hits.append(panels[-1][0])
        refined = infer(hits, STOPS + FOLLOWUP)
        paid = set()
        for k, packets in panels:
            if k != sum(hit >= 20 for _, hit, _ in packets):
                raise ValueError("Different sign tally")
            paid.update(check(packets))
        rows.append((hits, prediction, refined, sorted(paid)))
    return sha256(raw).hexdigest(), sha256(added).hexdigest(), rows


if __name__ == "__main__":
    print(report())
