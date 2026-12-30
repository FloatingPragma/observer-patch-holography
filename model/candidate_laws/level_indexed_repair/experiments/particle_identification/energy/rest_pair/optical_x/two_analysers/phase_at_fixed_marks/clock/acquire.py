"""Read the marked arrival at X against independently funded, matched motor returns."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
X = P["X"]
L = 32676876
GATE = 32676969
PAUSE = 32676874
TURNS = 10


def shot(opening, sense, original, mode):
    parent, ids, _, _, _ = opening
    inv = {i: u for u, i in ids.items()}
    b = P["N"]["fork"](parent)
    before = b.credit + b.debit
    ids_to_use = [ids[u] for u in original["funds"]]
    for i in ids_to_use:
        b.stock[i] += 1
    path = P["BOARD"]["flight"](sense)
    assert path.count(GATE) == path.count(PAUSE) == 1
    assert path[-13] == GATE and path[-6] == PAUSE
    motor, x, gate, pause = [ids[u] for u in (L, X, GATE, PAUSE)]
    taps = tuple(map(int, b.near[motor]))
    assert {inv[i] for i in taps} == {X, 32670739, 32676879}
    assert set(path[-13:]) & {L, *(inv[i] for i in taps)} == {X}
    view = P["N"]["View"](*(getattr(b, k).ctypes.data for k in P["N"]["FIELDS"]))
    backend = P["N"]["native"]().advance

    def half():
        result = backend(ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1)
        if result:
            raise RuntimeError(f"Native service returned {result}")

    while b.credit[gate] == parent.credit[gate]:
        assert not b.settled
        half()
    assert np.flatnonzero(b.stock[:-1] > 1).tolist() == [gate]
    assert not b.credit[x] and b.mask[motor] == 0 and not b.page[motor].any()
    start = P["ORIG"]["delta"](b, before, inv)
    cut = b.credit + b.debit
    ordinary = int(b.stock.sum())
    fuel = 1 + 3 * TURNS - int(b.stock[motor])
    assert fuel in (3 * TURNS, 3 * TURNS + 1)
    b.stock[motor] += fuel

    def park(i):
        assert b.stock[i] > 0
        b.stock[i] -= 1
        b.stock[b.a.sink] += 1

    if mode == "park":
        park(gate)
    turns = 0
    retired = []
    custody = []
    for _ in range(40):
        old_l = int(b.debit[motor])
        old_pause = int(b.credit[pause])
        old_c = b.credit.copy()
        half()
        sent = b.words(motor)[old_l:]  # L starts without incoming or earlier entries.
        assert not b.credit[motor] and len(sent) in (0, 3)
        if len(sent):
            assert sorted(map(int, sent)) == [0, 1, 2]
            turns += 1
            receipt = []
            for i in taps:
                new = b.words(i)[int(b.debit[i]) + int(old_c[i]) :]
                slot = 3 + list(b.priority[i]).index(motor)
                assert list(new).count(slot) == 1
                park(i)
                receipt.append(
                    [inv[i], int(old_c[i]) + list(new).index(slot) + 1, int(b.stock[i])]
                )
            retired.append(receipt)
            if custody and len(custody) == 1:
                assert turns == custody[0][1] + 1
                b.stock[b.a.sink] -= 1
                b.stock[pause] += 1
                custody.append(["release", turns, int(b.stock[pause])])
        if mode == "hold" and not custody and b.credit[pause] > old_pause:
            assert b.stock[pause] == 2
            park(pause)
            custody.append(["hold", turns, int(b.stock[pause])])
        assert int(b.stock.sum()) == ordinary + fuel and b.stock.min() >= 0
        if b.settled:
            break
    assert b.settled and turns == TURNS and (len(custody) == 2) == (mode == "hold")
    end = P["ORIG"]["delta"](b, cut, inv)
    xcut = P["local"](b, x, inv)
    assert xcut["stock"] == int(mode != "park") and xcut["door"] == 0
    return dict(
        start=start, end=end, retired=retired, custody=custody, fuel=fuel, x=xcut
    )


def campaign(width, sense, original):
    rows = {}
    for filt in P["FILTERS"]:
        op = P["prepare"](width, sense, filt)
        for first in (2, 4):
            for timing in ("early", "late"):
                key = f"{filt}/{first}/{timing}"
                modes = ["normal"]
                if key == "empty/2/early":
                    modes += ["hold", "park"]
                for mode in modes:
                    rows[key + "/" + mode] = shot(
                        op, sense, original["rows"][key], mode
                    )
    parent, ids, *_ = op
    inv = {i: u for u, i in ids.items()}
    sites = {
        int(u) for row in rows.values() for part in ("start", "end") for u in row[part]
    }
    charts = {
        str(u): [
            [inv.get(int(v)) for v in ar[ids[u]]]
            for ar in (parent.near, parent.priority)
        ]
        for u in sites
    }
    return dict(rows=rows, charts=charts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = {}
    for sense in (-1, 1):
        result = campaign(3, sense, original[str(sense)])
        wide = campaign(4, sense, original[str(sense)])
        assert result["rows"] == wide["rows"]
        data[str(sense)] = wide
        print("Both collars verified for sense", sense, flush=True)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as sink:
            sink.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
