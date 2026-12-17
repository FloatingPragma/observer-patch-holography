"""Positive occupancy as a route tag on the monitored fork, with all refusals."""

import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from . import bearing_candidates as b

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171329
END = 32
ALPHA = F(9, 10)
FLAGS = {728: 1, 776: 3, 730: 4, 777: 12}
NAMES = {0: "-", 1: "H", 3: "HJ", 4: "A", 12: "AB"}


def name(bits):
    return NAMES[bits & 3] + "/" + NAMES[bits & 12]


def stopped(layers, end=END, rng=None):
    """All monitored paths. Pool identical sites and positive-occupancy flags."""
    start = ALPHA if rng is None else int((rng.integers(10, size=b.N) < 9).sum())
    live = {(731, 0): start}
    by_visit = []
    for _ in range(end):
        for layer in (layers[2], layers[3], layers[0]):
            after = Counter()
            for (seat, bits), p in live.items():
                e = next((b.TREE[i] for i in layer if seat in b.TREE[i]), None)
                if e is None:
                    after[seat, bits] += p
                    continue
                k = p / 2 if rng is None else int(rng.integers(2, size=p).sum())
                for home, weight in zip(e, (k, p - k), strict=True):
                    if home == 728:
                        assert not bits & 4  # A cannot feed H before a return
                    if home in (776, 777):
                        assert bits & (1 if home == 776 else 4)
                    after[home, bits | FLAGS.get(home, 0)] += weight
            live = after
        # Check for first presence before layer 1. A miss leaves the marker idle.
        replies = Counter()
        for seat, bits in list(live):
            if seat in b.TREE[1]:
                replies[bits] += live.pop((seat, bits))
        by_visit.append(replies)
    return by_visit, sum(live.values())


def report():
    ranks, _ = b.panel()
    layers = b.sector(ranks).layers
    replies, late = stopped(layers, rng=np.random.default_rng(SEED))

    def named(c):
        return {name(key): value for key, value in sorted(c.items()) if value}

    totals = sum(replies, Counter())
    return {
        "manifest": b.survey.stream.PIN,
        "extension": b.survey.PIN,
        "seed": SEED,
        "attempts": b.N,
        "refused": b.N - sum(totals.values()) - late,
        "first_three_visits": [named(c) for c in replies[:3]],
        "deadline": END,
        "all_replies_by_deadline": named(totals),
        "still_away": late,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
