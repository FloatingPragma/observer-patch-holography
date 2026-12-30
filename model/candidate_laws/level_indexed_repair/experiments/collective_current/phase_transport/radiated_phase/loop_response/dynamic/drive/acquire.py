"""Actual opposite periodic work drives on the enrolled natural crest cuts."""

from copy import deepcopy
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
A, ENGINE = BASE["PARENT"], BASE["ENGINE"]
RING, OUT = BASE["RING"], BASE["OUT"]
FEED, CLOCK = A["ANCHOR"], A["CLOCK"]
MOTORS = (*BASE["MOTORS"], CLOCK)
SHAPES = {"A": (2, 1, 0, 1), "B": (0, 1, 2, 1), "C": (1, 1, 1, 1), "off": (0, 0, 0, 0)}
TICKS = 80


def shot(parent, ids, sites, drains, parity, shape, shutter):
    b = deepcopy(parent)
    view = ENGINE["View"](*(getattr(b, k).ctypes.data for k in ENGINE["FIELDS"]))
    engine = ENGINE["native"]()

    def jobs(i, n):
        if n:
            script = (ctypes.c_int32 * n)(*([i] * n))
            assert (
                engine.mounted(
                    ctypes.byref(view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    ctypes.addressof(script),
                    n,
                )
                == 0
            )

    before = {u: len(b.words(ids[u])) for u in sites}
    for m in MOTORS:
        assert b.stock[ids[m]] >= 1
        b.stock[ids[m]] += 3 * TICKS
    escrow = int(b.stock[b.a.sink])
    initial = int(b.stock.sum())
    feeder_cost = 0
    fee = []
    for tick in range(TICKS):
        for m in MOTORS:
            jobs(ids[m], 3)
            for v in drains[m]:
                b.stock[ids[v]] -= 1
                b.stock[b.a.sink] += 1
        take = shape[tick % 4] if tick < 40 else 0
        turns = (2 if shutter else take) if tick < 40 else 0
        feeder_cost += 3 * turns
        b.stock[ids[FEED]] += 3 * turns
        for _ in range(turns):
            jobs(ids[FEED], 3)
            for v in drains[FEED]:
                if v != RING[0]:
                    b.stock[ids[v]] -= 1
                    b.stock[b.a.sink] += 1
        holds = turns - take
        assert b.stock[ids[RING[0]]] >= holds
        b.stock[ids[RING[0]]] -= holds
        b.stock[b.a.sink] += holds
        fee.append(holds)
        for u in RING[(tick + parity) % 2 :: 2]:
            i = ids[u]
            jobs(i, min(3, max(int(b.stock[i]) - 1, 0)))
    assert all(b.stock[ids[m]] == parent.stock[ids[m]] for m in MOTORS)
    assert int(b.stock.sum()) == initial + feeder_cost and b.stock.min() >= 0
    assert max(b.stock[ids[u]] for u in RING) <= 1
    return dict(
        words={str(u): b.words(ids[u])[before[u] :].tobytes().hex() for u in sites},
        ring=[int(b.stock[ids[u]]) for u in RING],
        cost=feeder_cost,
        held=fee,
        collector=int(b.stock[b.a.sink]) - escrow,
    )


def campaign(key, arm, raw, survey, pulse, clocks):
    r, d = map(int, key.split("/")[-2:])
    row = {}

    def cut(bank, watched, when):
        if when != "crest":
            return
        parent = deepcopy(bank)
        old = {u: len(parent.words(i)) for u, i in watched.items()}
        parent.advance(limit=1, reverse=bool(r))
        arrival = {
            str(u): parent.words(i)[old[u] :].tobytes().hex()
            for u, i in watched.items()
        }
        assert arrival == pulse["crest"]["pass"]["arrivals"] == clocks["arrival"]

        def addr(i):
            return 2 * int(parent.a.names[int(i) // 2]) + int(i) % 2

        ids = {addr(i): i for i in range(parent.a.sink)}
        selected = set(RING) | set(MOTORS) | {FEED}
        sites = selected | {addr(j) for u in selected for j in parent.near[ids[u]]}
        drains = {u: [addr(j) for j in parent.near[ids[u]]] for u in (*MOTORS, FEED)}
        assert not set(RING).intersection([v for m in MOTORS for v in drains[m]])
        assert not set(MOTORS).intersection([v for m in MOTORS for v in drains[m]])
        assert set(drains[FEED]).intersection(RING) == {RING[0]}
        chart = {
            str(u): [
                [addr(j) for j in arr[ids[u]]] for arr in (parent.near, parent.priority)
            ]
            for u in sites
        }
        start = {
            str(u): [
                int(parent.stock[ids[u]]),
                int(parent.hand[ids[u]]),
                int(parent.credit[ids[u]]),
                int(parent.debit[ids[u]]),
            ]
            for u in sites
        }
        assert all(start[u] == x for u, x in clocks["start"].items())
        trials = {}
        for p in (0, 1):
            for label, shape in SHAPES.items():
                for shutter in (False, True):
                    trials[f"{p}/{label}/{int(shutter)}"] = shot(
                        parent, ids, sites, drains, p, shape, shutter
                    )
        row.update(start=start, chart=chart, arrival=arrival, trials=trials)

    result = A["campaign"](bool(r), d, arm, raw, cut)
    assert json.loads(json.dumps(result)) == survey
    return row


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    root = HERE.parents[1]
    load = BASE["load"]
    raw, survey, pulse, clocks = [
        load(p)
        for p in (
            root.parent / "wider.json.gz",
            root / "books.json.gz",
            root / "pulses.json.gz",
            HERE.parent / "books.json.gz",
        )
    ]
    data = {}
    for k, arms in clocks.items():
        data[k] = {}
        for arm in arms:
            data[k][arm] = campaign(
                k, arm, raw[k][arm], survey[k][arm], pulse[k][arm], clocks[k][arm]
            )
            print(k, arm, flush=True)
    data = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data


if __name__ == "__main__":
    main()
