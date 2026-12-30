"""Acquire independent comparisons of two sets of local book prefixes."""

from pathlib import Path
import gzip
import json
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, prepare
from continuation import reserve, advance_reserved


def doors(books):
    # Previous issues, including those to collectors, are payer records.
    def next_side(word):
        return (next(k & 7 for k in reversed(word) if k & 7 < 3) + 1) % 3
    return "".join(str(next_side(word)) for word in books.values())


def clip(near, books, reverse, high, losses=2):
    """Peel only terminal payments, closing the same contact at both ends."""
    inlet = {u: sorted((v for v in ns if v >= 0), reverse=reverse) for u, ns in near.items()}
    at = {u: len(w) for u, w in books.items()}
    choose = max if high else min

    def last(u):
        return books[u][at[u] - 1] if at[u] else 7

    def collector(u):
        k = last(u) & 7
        return k < 3 and near[u][k] < 0

    drains = {u for u in near if collector(u)}
    affected = set()
    gone = 0
    while True:
        if gone < losses and drains:
            u = choose(drains)
            drains.remove(u)
            at[u] -= 1
            affected.add(u)
            gone += 1
            if collector(u):
                drains.add(u)
            continue
        options = {}
        for v in affected:
            r = last(v)
            if 3 <= r & 7 < 6:
                u = inlet[v][(r & 7) - 3]
                q = last(u)
                if q & 7 < 3 and near[u][q & 7] == v:
                    assert r >> 3 == q >> 3
                    options[u] = v
        if not options:
            break
        u = choose(options)
        v = options[u]
        at[u] -= 1
        at[v] -= 1
        affected.add(u)
        for t in (u, v):
            if collector(t):
                drains.add(t)
    assert gone == losses
    prefix = {u: w[:at[u]] for u, w in books.items()}
    tail = {}
    for u in sorted(affected):
        before = int(np.count_nonzero((prefix[u] & 7) >= 3))
        tail[str(u)] = [before, books[u][at[u]:].tobytes().hex()]
    return {"start": doors(prefix), "tail": tail}


def setup(level, seed, reverse):
    a = prepare(level, seed=seed, reverse_priority=reverse)
    bank = Settlement(a).advance(reverse=reverse)
    assert bank.settled
    near = {int(u): [int(v) if v != a.sink else -1 for v in a.near[u]]
            for u in np.flatnonzero(a.active)}
    books = {u: bank.words(u) for u in near}
    assert all(len(w) >= 3 for w in books.values())
    return bank, near, books


def grants(bank, near, inputs):
    # One shared, paid, destructive read after the scientific clearance.
    trial = reserve(bank, inputs)
    advance_reserved(trial, inputs)
    assert trial.settled
    probe = reserve(trial, list(near))
    advance_reserved(probe, list(near))
    assert probe.settled
    first = []
    flow = {}
    for u in near:
        a, b = len(bank.words(u)), len(trial.words(u))
        if a != b:
            flow[str(u)] = trial.words(u)[a:].tobytes().hex()
        word = probe.words(u)[b:]
        first.append(str(next(k & 7 for k in word if k & 7 < 3)))
    return {"end": "".join(first), "flow": flow}


def run(held):
    seed = 1801 if held else 1477
    samples = {}
    for level in (0, 1, 2, 3, 4, 202):
        bank, near, books = setup(level, seed, held)
        item = {
            "near": {str(u): ns for u, ns in near.items()},
            "end": doors(books),
            "cuts": [clip(near, books, held, high) for high in (False, True)],
        }
        if level <= 1:
            hubs = [u for u, ns in near.items() if min(ns) >= 0]
            hub = max(hubs) if held else min(hubs)
            a, b, c = near[hub]
            item["hub"] = hub
            item["purchases"] = [grants(bank, near, batch) for batch in (
                [a], [b], [c], [hub, hub], [a, b], [hub] * 3, [a, b, c],
            )]
        samples[str(level)] = item
        print(level, len(books), [len(t["tail"]) for t in item["cuts"]], flush=True)
    return samples


if __name__ == "__main__":
    if not __debug__ or not set(sys.argv[1:]) <= {"--held", "--record"}:
        raise SystemExit("Enable assertions and select --held for the second seed.")
    held = "--held" in sys.argv
    path = HERE / ("second.json.gz" if held else "first.json.gz")
    data = run(held)
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
