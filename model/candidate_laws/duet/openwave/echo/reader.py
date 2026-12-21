"""Read the two returns from matched local versions. No dynamics or global duration."""

from collections import Counter, defaultdict
from itertools import pairwise
from math import exp, sqrt
from typing import NamedTuple

import numpy as np

from . import archive

OUTBOUND = ((0, 1, 2, 9, 18, 13), (0, 6, 16, 11, 12, 13))


def rate(q):
    return exp(((3 + sqrt(5)) - q) / 32)


class Mark(NamedTuple):
    version: int
    ticks: int
    kept: int
    price: int


class Receipt(NamedTuple):
    sent: Mark
    received: Mark
    keep: bool
    sign: int


def books(data):
    """Retain local clocks and shared approvals only. Check all the private coins."""
    contacts = archive.layout()[2]
    armed = data["start"]
    versions, ticks, kept = ([0] * 20 for _ in range(3))
    stamps, faces = defaultdict(list), []
    coins = [np.random.default_rng([2026122117, *data["key"], h + 1]) for h in range(20)]
    for k, i, j, ready, mask, _, before, _, _ in data["packets"][armed:]:
        homes = contacts[k, i, j]
        marks = []
        for slot, h in enumerate(homes):
            q = before["reserve2"][slot]
            bit = (ready >> slot) & 1
            keep = (mask >> slot) & 1
            if bit:
                assert keep == int(coins[h].random() < 0.6 / rate(q))
            versions[h] += 1
            ticks[h] += bit
            kept[h] += keep
            if h == 0 and k == 1 and bit:
                faces.append((versions[h], q))
            if k == 0 and ready == 3:
                marks.append(Mark(versions[h], ticks[h], kept[h], q))
        if marks:
            a, b = homes
            x, y = marks
            (e,) = before["electric"]
            stamps[a, b].append(Receipt(x, y, mask == 3, e))
            stamps[b, a].append(Receipt(y, x, mask == 3, -e))
    return dict(stamps), faces


def trace(stamps, route, calibrated):
    """Join on the common home. Never compare the versions of distinct homes."""
    last = 0
    trip = []
    for a, b in pairwise(route + route[-2::-1]):
        choices = (r for r in stamps[a, b] if r.sent.version > last and (r.keep or not calibrated))
        event = min(choices, key=lambda r: r.sent.version)
        trip.append(event)
        last = event.received.version
    return trip


def read(stamps, faces):
    """The arm, iteration and source settings are withheld from this reader."""
    answers = {}
    for route in OUTBOUND:
        arm = route[1]
        trip = trace(stamps, route, False)
        corrected = trace(stamps, route, True)
        first, end = trip[0], trip[-1]
        assert first.sign == -end.sign and first.sign in (-1, 0)
        assert not any(e.sign for e in trip[1:-1])
        assert end.received.version <= corrected[-1].received.version

        def elapsed(a, b):
            return b.ticks - a.ticks, b.version - a.version

        answers[arm] = dict(
            written=first.sign != 0,
            ticks=end.received.ticks,
            calibrated=corrected[-1].received.kept,
            clock0=elapsed(first.sent, end.received),
            partner=elapsed(first.received, end.sent),
            face=Counter(q for v, q in faces if v <= end.received.version),
            load=Counter(e.sent.price + e.received.price for e in trip),
        )
    for score in ("ticks", "calibrated"):
        assert answers[1][score] != answers[6][score]
    return answers
