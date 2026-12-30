"""Add an unmarked second issue at the optical emitter on the same paying visit."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "acquire.py"))
P, bench = L["P"], L["bench"]
Y, M = 32674307, 32676868
PILOT = json.loads(gzip.decompress((HERE / "pilot.json.gz").read_bytes()))
EXTEND = (
    (456, 463, 458, 501, 502),
    (445, 446, 441, 418, 423),
    (1824, 1831, 1826, 1989, 1990),
)
DELAY = (43, 58, 63, 56, 45)
SIGNAL = L["GUIDE"] + L["RAILS"][0]
LOCAL = set(L["READY"]) | {
    32674328,
    33360898,
    33363992,
    32676871,
    32676864,
    32676866,
    32670725,
    32670726,
    M,
}


def lengthen(guide, loops):
    for detour in loops:
        j = guide.index(detour[0])
        assert guide[j + 2] == detour[-1]
        guide = guide[:j] + list(detour) + guide[j + 3 :]
    return guide


@cache
def mesh(width):
    sites = set(SIGNAL + PILOT) | LOCAL | set(map(int, L["OLD"]["rosters"]))
    for ring in (*EXTEND, DELAY):
        sites.update(ring)
    for _ in range(width - 1):
        sites |= {v for u in sites for v in P.chart(u)}
    a = P.native_map(sites)
    ids = {2 * h + j: 2 * i + j for i, h in enumerate(a.names) for j in (0, 1)}
    order = np.sort(a.near, axis=1)
    order[order == a.sink] = -1
    return replace(a, priority=order, mask=np.zeros_like(a.mask)), ids


def cold(width, turn, n, control, reverse):
    a, ids = mesh(width)
    stock = np.zeros_like(a.stock)
    hand = np.zeros_like(a.hand)
    priority = a.priority.copy()
    if reverse:
        priority[ids[M]] = priority[ids[M], ::-1]
    _, loc, _, sense = bench["base"](15, 2, turn)
    for u in map(int, L["OLD"]["rosters"]):
        hand[ids[u]] = sense[loc(u)]
        stock[ids[u]] = 1
    for j, u in enumerate(bench["SHUTTERS"]):
        stock[ids[u]] = int(j % 3 == 2)
    for u, v in L["READY"].items():
        hand[ids[u]] = P.chart(u).index(v)
        stock[ids[u]] = int(u != Y)
    # Leave every unused side branch funded, so the test changes only doors.
    for u in PILOT + SIGNAL + list(DELAY) + [v for loop in EXTEND for v in loop]:
        stock[ids[u]] = 1
    for seq in (
        lengthen(PILOT, EXTEND[:n])[1:],
        lengthen(SIGNAL, (DELAY,) if control == "delay" else ()) + [Y],
    ):
        for u, v in zip(seq, seq[1:]):
            hand[ids[u]] = P.chart(u).index(v)
    assert P.chart(1940)[:2] == (2035, 1943) and hand[ids[1940]] == 0
    if control == "stop":
        stock[ids[2011]] = 0
    if control == "alone":
        stock[ids[1943]] = 0
    return P.Settlement(
        replace(a, stock=stock, hand=hand, priority=priority)
    ).advance(), ids


def settings():
    for n in range(4):
        for t in (1, -1):
            yield t, n, "both", False
            if n in (1, 2):
                yield t, n, "both", True
        yield 1, n, "delay", False
    yield 1, 2, "stop", False
    yield 1, 2, "alone", False


def run(width):
    starts, upstream, rows = {}, {}, {}
    for turn, n, ctl, rev in settings():
        blank, ids = cold(width, turn, n, ctl, rev)
        label = f"{turn}/{n}/{ctl}/{int(rev)}"
        for s in L["SOURCES"]:
            before, launch = L["payment"](blank, ids, s)
            assert starts.setdefault(s, launch) == launch
            grant = [ids[1940]] * 2
            bank = P.reserve(before, grant)
            P.advance_reserved(bank, grant)
            assert bank.settled and bank.stock.max() <= 1
            old = before.credit + before.debit
            head, tail = {}, {}
            for index in np.flatnonzero(old != bank.credit + bank.debit):
                i = int(index)
                u = 2 * bank.a.names[i // 2] + i % 2
                (tail if u in LOCAL else head)[u] = (
                    bank.words(i)[int(old[i]) :].tobytes().hex()
                )
            assert upstream.setdefault(label, head) == head
            rows[label + f"/{s}"] = tail
        print(width, label, flush=True)
    return dict(launch=starts, head=upstream, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(2)
    assert data == run(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("54 double issues and controls match both collars.")
