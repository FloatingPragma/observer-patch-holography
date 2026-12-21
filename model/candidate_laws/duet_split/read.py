"""Project the two collectors' tapes onto receipt, tick and acceptance counts."""

import gzip
from hashlib import sha256
import json

import numpy as np

from .release import (
    ARCHIVE,
    DELAYS,
    EXTRA,
    OFFSET,
    OUT,
    PROBES,
    REPEATS,
    apparatus,
    extra_keys,
    keys,
)


def observe(rows, contacts, route=OUT):
    """Only participants, proposals and answers. Ignore prices and impulse tags."""
    first = ticks = questions = delay = later = 0
    h, collector, peer, target, meter = route
    offer = []
    for kind, edge, choice, mask, result, *_ in rows:
        a, b = contacts[edge]
        if kind == "reserve":
            payment = (b, a) if choice else (a, b)
            receive_tick = (mask >> (1 - choice)) & 1
            if payment == (0, collector):
                first += result == "transferred"
            elif payment == (peer, collector):
                questions += 1
                ticks += receive_tick
            elif payment == (meter, h):
                delay += receive_tick
            elif payment == (h, meter):
                later += result == "transferred"
        elif (a, b) == (h, target) and not offer:
            offer.append(result)
    assert questions == PROBES and len(offer) == 1
    assert 0 <= first <= 2 and 0 <= later <= 2
    assert not later or offer[0] == "odd"
    return first, ticks, delay, offer[0], later


def archive(path=ARCHIVE):
    raw = gzip.decompress(path.read_bytes())
    return sha256(raw).hexdigest(), json.loads(raw)


def extra_count():
    digest, runs = archive(EXTRA)
    contacts = [tuple(x) for x in apparatus()[0][0].pair.tolist()]
    counts = np.zeros((3, 1, 4), dtype=int)
    for _, rows in zip(extra_keys(), runs, strict=True):
        first, _, delay, outcome, later = observe(rows, contacts)
        assert delay == OFFSET and outcome in ("odd", "waiting")
        counts[first, 0, later if outcome == "odd" else 3] += 1
    return digest, counts


def count():
    digest, runs = archive()
    contacts = [tuple(x) for x in apparatus()[0][0].pair.tolist()]
    # The four columns are 0,1,2 and wait at full price.
    # At reduced price they are 0,1,refuse and wait.
    counts = np.zeros((2, 2, 3, len(DELAYS), 4), dtype=int)
    clocks = np.zeros((2, 2, 3, 2), dtype=int)
    controls = np.zeros((2, 2), dtype=int)
    for (arm, i), rows in zip(keys(), runs, strict=True):
        first, ticks, delay, outcome, later = observe(rows, contacts)
        j = i // REPEATS[arm]
        assert delay == DELAYS[j]
        if arm >= 2:
            assert first == 1 and later == 0 and outcome in ("odd", "waiting")
            controls[arm - 2, int(outcome == "odd")] += 1
            continue
        if outcome == "odd":
            assert later <= 2 - arm
            column = later
        elif outcome == "waiting":
            column = 3
        else:
            assert outcome == "insufficient_reserve" and arm == 1
            column = 2
        counts[arm, i % 2, first, j, column] += 1
        clocks[arm, (i // 2) % 2, first] += ticks, PROBES - ticks
    return digest, counts, clocks, controls
