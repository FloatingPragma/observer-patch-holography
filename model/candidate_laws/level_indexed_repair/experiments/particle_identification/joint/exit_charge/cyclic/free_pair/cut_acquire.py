"""Run prior source lists into a passive fan without restarting the bank."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fan_acquire import ANCHORS, Settlement, setup
from engine import FIELDS, View, native
from cuts import tapes


def collect(level, width=1):
    mesh, loc, labs, roster = setup(level, width, ANCHORS[level][:1])
    source, _, _, _ = labs[0]
    src = [loc(u) for u in source]
    rim = []
    for i, u in enumerate(source):
        row = roster[str(u)]
        k = row.index(source[i-1])
        mesh.hand[src[i]] = k
        rim.append(loc(row[(k+2) % 3]))
    mesh.stock[rim] = 0
    reverse = np.sort(mesh.priority, axis=1)[:, ::-1].copy()
    ids = {u: loc(int(u)) for u in roster}

    def run(prefix, priority):
        b = Settlement(replace(mesh, priority=priority)).advance()
        capacity = np.zeros(mesh.sink+1, np.int64)
        capacity[list(ids.values())] = 8
        capacity[src + rim] = 4096
        b.start = np.r_[np.int64(0), capacity.cumsum()]
        b.tape = np.zeros(int(b.start[-1]), np.uint8)
        b.front = np.zeros((2, 4096), np.int64)
        view = View(*(getattr(b, k).ctypes.data for k in FIELDS))

        def settle():
            # Reset the quiescence counter only. Never rewind the lane or books.
            b.progress[1] = 0
            err = native().advance(ctypes.byref(view), mesh.sink, mesh.bea,
                                   b.front.shape[1], 0, -1)
            assert not err and b.settled and not b.stock[mesh.sink]

        for digit in "2"*27 + prefix:
            b.stock[src[int(digit)]] += 1
            settle()
            assert b.stock[rim].sum() == 1
            b.stock[rim] = 0
        assert np.array_equal(b.stock, mesh.stock)
        b.stock[rim + src] += 1
        settle()
        assert b.stock.sum() == mesh.stock.sum() + 12
        books = {u: b.words(i).tobytes().hex() for u, i in ids.items()
                 if b.debit[i] or b.credit[i]}
        assert sum(map(len, books.values())) == 4*int(b.debit.sum())
        return books

    return {key: [run(prefix, order) for order in (mesh.priority, reverse)]
            for key, prefix in tapes().items()}


def run(record):
    data = {str(level): collect(level) for level in ANCHORS}
    assert collect(202, 2) == data["202"]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "cuts.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both priorities and both Level 202 collars match all continuous books.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
