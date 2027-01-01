"""One free opening. Check every entrance, then make paired purchases on copies."""

import ctypes as C
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
WATCH = run_path(str(HERE.parent / "paired/native_cuts.py"))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import FIELDS, Settlement, View, native  # noqa: E402
from opening import prepare  # noqa: E402

IDS = [0, 3, 10, 25, 12, 5, 8, 19, 21, 36, 23, 40, 42, 14, 29, 7, 18, 9, 2]
D = 1566624
# Number issued at the inlet on each fork, with the feeder still connected.
DOSE = {
    0: 1274802,
    1: 1132233,
    2: 1201130,
    3: 1223981,
    4: 1212951,
    6: 1212590,
    7: 1254065,
    8: 1251473,
    12: 1257862,
}


def fixture():
    src = prepare(202, seed=1492, reverse_priority=False)
    sink = (max(*IDS, int(src.bea)) // 2 + 1) * 2
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    priority = np.full_like(near, -1)
    active = np.zeros(sink + 1, dtype=bool)
    active[IDS] = True
    assert src.active[IDS].all()
    for u in IDS:
        near[u] = [v if v in IDS else sink for v in src.near[u]]
        peers = [int(v) for v in src.priority[u] if v in IDS]
        priority[u, : len(peers)] = peers
    stock = active.astype(np.int32)
    stock[IDS[-1]] += 76000000
    return replace(
        src,
        names=src.names[: sink // 2],
        sink=sink,
        near=near,
        priority=priority,
        active=active,
        stock=stock,
        hand=src.hand[: sink + 1].copy(),
        mask=np.zeros_like(stock, dtype=np.uint8),
        sources=[IDS[-1]],
    )


def release(a, reverse):
    bank = Settlement(a)
    site = IDS[15]
    j = a.near[site].tolist().index(IDS[0])
    n = int(bank.expected[2][site, j])
    assert n == 1698139
    old = np.full(n, -1, dtype=np.int32)
    pv = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    tag = np.array(IDS, dtype=np.int32)
    watcher = WATCH["compile_watcher"](15)
    assert not watcher.watch(
        native().advance,
        C.byref(pv),
        a.sink,
        a.bea,
        bank.front.shape[1],
        reverse,
        tag.ctypes.data,
        j,
        old.ctypes.data,
        n,
    )
    assert bank.settled and (old == 0).all()
    bank.advance(0)
    print(n, "entrances, zero overlaps", flush=True)
    return bank


def books(bank):
    return b"".join(
        len(bank.words(i)).to_bytes(4, "little") + bank.words(i).tobytes()
        for i in IDS[:15]
    )


def buy(bank, source, inlet, reverse):
    budget = {IDS[0]: inlet}
    if source > 0:
        budget[IDS[source]] = D
    child = reserve(bank, budget)
    advance_reserved(child, budget, reverse=reverse)
    assert child.settled and not child.remaining
    records = []
    for i in IDS:
        seq = child.words(i)[len(bank.words(i)) :]
        values = np.bincount(seq, minlength=6)
        assert len(values) == 6
        records.append(values.tolist())
    return [source, inlet, records]


def collect(reverse):
    a = fixture()
    bank = release(a, reverse)
    tapes = books(bank)
    assert (
        sha256(tapes).hexdigest()
        == "ad861ecf6dee9ff0c8df675ee517a571d9cbaf1a6aa519c001a7fb0782d05b1e"
    )
    tests = [buy(bank, -1, 1, reverse)]
    for source, inlet in DOSE.items():
        tests.append(buy(bank, source, inlet, reverse))
    tests.append(buy(bank, 0, DOSE[0] - 1, reverse))
    chart = dict(
        ids=IDS,
        level=202,
        seed=1492,
        priority=False,
        sink=a.sink,
        doors=a.near[IDS].tolist(),
        incoming=a.priority[IDS].tolist(),
        first=a.hand[IDS].tolist(),
        stock=a.stock[IDS].tolist(),
        purchases=tests,
        inlet_entrances=1698139,
        overlaps=0,
        all_tapes=[sha256(bank.words(i).tobytes()).hexdigest() for i in IDS],
    )
    return tapes, json.dumps(chart, indent=1, sort_keys=True).encode() + b"\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    tapes, chart = collect(False)
    assert (tapes, chart) == collect(True)
    if sys.argv[1:]:
        with (HERE / "reports.gz").open("xb") as f:
            f.write(compress(tapes, compresslevel=5, mtime=0))
        with (HERE / "orders.json").open("xb") as f:
            f.write(chart)
    assert decompress((HERE / "reports.gz").read_bytes()) == tapes
    assert (HERE / "orders.json").read_bytes() == chart
    print("All local books and purchase counts agree under both traversals.")
