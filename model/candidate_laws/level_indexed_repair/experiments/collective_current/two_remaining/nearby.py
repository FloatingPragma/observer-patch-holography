"""Cross-check causal counts for the three possible monitored contacts at each reader."""

from bisect import bisect_left
from collections import deque
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SAVED = HERE / "nearby.json.gz"


def swap(a, centre, neighbour):
    # The kernel monitors lane zero at index 0 and its odd partner. Move
    # whole homes, keeping door order, priority and the physical collectors.
    even, odd = (neighbour, centre) if centre % 2 else (centre, neighbour)
    assert even % 2 == 0 and odd % 2 == 1
    idx = np.arange(a.sink + 1, dtype=np.int32)
    if even:
        idx[[0, 1, even, even+1]] = [even, even+1, 0, 1]
    priority = a.priority[idx]
    valid = priority >= 0
    priority[valid] = idx[priority[valid]]
    b = replace(a, names=[a.names[k//2] for k in idx[:-1:2]], bea=int(idx[odd]),
                sources=idx[a.sources].tolist(), hand=a.hand[idx], mask=a.mask[idx],
                stock=a.stock[idx], active=a.active[idx], near=idx[a.near[idx]],
                priority=priority)
    return b, idx


def observe(initial, run, settlement, centre):
    result = []
    for neighbour in initial.priority[centre].tolist():
        assert 0 <= neighbour < initial.sink
        other, idx = swap(initial, centre, neighbour)
        repeat = settlement(other).advance(reverse=True)
        assert repeat.settled
        for h in range(initial.sink):
            k = idx[h]
            assert other.address(k) == initial.address(h)
            if initial.active[h]:
                assert run.words(h).tobytes() == repeat.words(k).tobytes()
        marks = [r["latestForeignCredit"] for r in repeat.journal(idx[centre])
                 if r["kind"] == "credit"]
        result.append(marks)
    return result


def acquire(prepare, settlement):
    for seed in (1477, 74831):
        for level in range(3):
            for reverse in (False, True):
                initial = prepare(level, seed=seed, reverse_priority=reverse)
                run = settlement(initial).advance()
                assert run.settled
                both = [observe(initial, run, settlement, h) for h in (0, initial.bea)]
                yield [seed, level, reverse, run.fingerprint(), both]


def neighbours(a, run, settlement, h, v):
    return [int(a.near[h].tolist().index(v)), int(a.priority[h].tolist().index(v)),
            run.words(h).tobytes().hex(), observe(a, run, settlement, h)]


def past(tickets, centre, entry):
    """Trace the previous sender prefix needed by each incoming ticket, without marks."""
    mesh = tickets.run.a
    pending = deque([(centre, entry+1)])
    end = {}
    while pending:
        h, stop = pending.popleft()
        if end.get(h, 0) >= stop:
            continue
        end[h] = stop
        raw, positions = tickets.book(h)
        # Only the last required ticket on each incoming side matters.
        # Its sender's prefix contains all previous tickets on that side.
        for slot, incoming in enumerate(positions[3:]):
            n = bisect_left(incoming, stop)
            if n:
                u = int(mesh.priority[h, slot])
                door = mesh.near[u].tolist().index(h)
                source, where = tickets.book(u)
                issue = where[door][n-1]
                assert raw[incoming[n-1]] >> 3 == source[issue] >> 3
                pending.append((u, issue+1))

    def credit(h):
        rows = tickets.book(h)[1]
        return sum(bisect_left(row, end.get(h, 0)) for row in rows[3:])

    return credit


def compare(tickets, pair, u, v, ordinals):
    """Verify both local counts and count the same six readers at each endpoint."""
    mesh = tickets.run.a
    physical = [u, v]
    patch = {u, v, *mesh.near[u].tolist(), *mesh.near[v].tolist()}
    assert len(patch) == 6 and mesh.sink not in patch
    result = []
    for side, number in zip((1, 0, 1), ordinals, strict=True):
        readings = []
        for h in (side, 1-side):
            here = physical[h]
            door, slot, raw, charts = pair[h]
            op = door if h == side else slot + 3
            entry = tickets.book(here)[1][op][number-1]
            credit = past(tickets, here, entry)
            i = credit(here)
            assert i == sum(b % 8 >= 3 for b in bytes.fromhex(raw)[:entry+1])
            local = [credit(k) for k in mesh.priority[here].tolist()]
            assert local == [row[i-1] for row in charts]
            readings.append([i, i + sum(local), sum(credit(k) for k in patch)])
        assert readings[0][2] < readings[1][2]
        result.append(readings)
    return result


def reserved(prepare, settlement):
    tickets = run_path(str(HERE / "pair_acquire.py"))["Tickets"]
    for level, u, v in ((1, 84, 87), (2, 282, 267)):
        for seed in (1477, 74831, 93313, 93314):
            for reverse in (False, True):
                a = prepare(level, seed=seed, reverse_priority=reverse)
                run = settlement(a).advance()
                assert run.settled
                both = [neighbours(a, run, settlement, h, k) for h, k in ((u, v), (v, u))]
                numbers = (2, 37, 156) if level == 1 else (2, 24, 584)
                comparisons = compare(tickets(run), both, u, v, numbers)
                yield [seed, level, reverse, run.fingerprint(), both, comparisons]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement, VERSION, prepare

    assert VERSION == "level_indexed_repair/0.1"
    if "--reserved" in sys.argv:
        SAVED = HERE / "same_six.json.gz"
        trials = list(reserved(prepare, Settlement))
    else:
        trials = list(acquire(prepare, Settlement))
    raw = json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv:
        with SAVED.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(SAVED.read_bytes()) == raw
    print(sha256(raw).hexdigest())
