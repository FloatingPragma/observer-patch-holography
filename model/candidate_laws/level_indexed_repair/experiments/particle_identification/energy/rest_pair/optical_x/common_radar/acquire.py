"""Run a prepaid neighbouring motor on intact copies of two native flight preparations."""

from copy import copy
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
HALVES = 22
POWER = 30
OPENINGS = run_path(str(HERE / "openings.py"))
with OPENINGS["preparation_imports"]():
    from engine import FIELDS, View, native


def fork(parent):
    # A prospectively bounded acquisition can write at most three entries per
    # register per half-service. Allocation and old ordinals do not set a date.
    b = copy(parent)
    for field in (
        "stock",
        "hand",
        "mask",
        "sent",
        "credit",
        "debit",
        "page",
        "offer",
        "ack",
        "known",
        "direct",
        "progress",
        "first",
    ):
        setattr(b, field, getattr(parent, field).copy())
    used = b.credit + b.debit
    b.start = np.r_[np.int64(0), np.cumsum(used + 3 * HALVES)]
    b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
    for i in np.flatnonzero(used):
        b.tape[b.start[i] : b.start[i] + used[i]] = parent.words(i)
    front = parent.front
    b.front = np.zeros((2, front.shape[1] + 3 * HALVES), dtype=np.int64)
    b.front[:, : front.shape[1]] = front
    return b


def shot(opened, endpoint, mode="powered", priority="native"):
    parent, ids = opened["bank"], opened["ids"]
    names = {int(i): int(u) for u, i in ids.items()}
    route = [int(u) for u in opened["sites"]]
    a, motor = ids[route[0]], ids[opened["motor"]]
    b = fork(parent)
    taps = list(map(int, b.near[motor]))
    assert len(set(taps)) == 3 and a in taps and b.stock[a] == 2
    assert list(np.flatnonzero(b.stock[:-1] > 1)) == [a]
    motor_resident = int(b.stock[motor])
    assert motor_resident in (0, 1)
    power = 0 if mode == "undriven" else POWER
    if power:
        b.stock[motor] += power + 1 - motor_resident
    if endpoint:
        v = ids[route[endpoint]]
        predecessor = ids[route[endpoint - 1]]
        b.hand[v] = list(map(int, b.near[v])).index(predecessor)
        if mode == "vacant":
            assert b.stock[v] == 1
            b.stock[v] -= 1
            b.stock[b.a.sink] += 1
    if mode == "motor-only":
        b.stock[a] -= 1
        b.stock[b.a.sink] += 1
    if priority != "native":
        b.priority = b.priority.copy()
        others = [int(u) for u in b.priority[a] if u != motor]
        b.priority[a] = [motor, *others] if priority == "first" else [*others, motor]
        b.a = replace(b.a, priority=b.priority)
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    advance = native().advance
    total = int(b.stock.sum())
    cut = b.credit + b.debit
    retired, turns, trace, custody = [], [], [], []
    hold_site = ids[route[1]]
    for _ in range(HALVES):
        previous = b.debit.copy()
        err = advance(ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1)
        if err:
            raise RuntimeError(f"Native service returned {err}")
        paid = np.flatnonzero(previous != b.debit)
        for i in paid:
            count = int(b.debit[i] - previous[i])
            if i == motor and power and mode != "unretired":
                assert count == 3
                words = b.words(i)[-3:].tolist()
                assert sorted(w % 8 for w in words) == [0, 1, 2]
                turns.append(int(b.debit[i] - parent.debit[i]))
                for t in taps:
                    retired.append(
                        [
                            names[t],
                            int(b.credit[t]),
                            int(b.debit[t]),
                            int(b.stock[t]),
                            int(b.stock[b.a.sink]),
                        ]
                    )
                    b.stock[t] -= 1
                    b.stock[b.a.sink] += 1
            else:
                for word in b.words(i)[-count:]:
                    dest = b.near[i, int(word) % 8]
                    trace.append([names[i], names[int(dest)], int(word)])
        if mode == "wait" and len(custody) < 2:
            if not custody and b.credit[hold_site] > parent.credit[hold_site]:
                assert b.stock[hold_site] == 2
                custody.append(["hold", int(b.credit[hold_site]), len(turns)])
                b.stock[hold_site] -= 1
                b.stock[b.a.sink] += 1
            elif custody and len(turns) == custody[0][2] + 2:
                custody.append(["release", int(b.credit[hold_site]), len(turns)])
                b.stock[b.a.sink] -= 1
                b.stock[hold_site] += 1
        assert int(b.stock.sum()) == total and b.stock.min() >= 0
        if mode == "unretired" and b.debit[a] > parent.debit[a] + 1:
            break
        if b.debit[a] >= parent.debit[a] + 2 or b.settled:
            break
    changes = b.credit + b.debit - cut
    pages = {
        str(names[int(i)]): b.words(i)[cut[i] :].tobytes().hex()
        for i in np.flatnonzero(changes)
    }
    present = [int(i) for i in np.flatnonzero(changes)]

    def chart(arr, i):
        return [names.get(int(v)) for v in arr[i]]

    return dict(
        pages=pages,
        route=trace,
        turns=turns,
        retired=retired,
        motor_resident=motor_resident,
        power=power,
        custody=custody,
        origin={
            str(names[i]): [int(parent.credit[i]), int(parent.debit[i])]
            for i in present
        },
        doors={str(names[i]): chart(b.near, i) for i in present},
        priority={str(names[i]): chart(b.priority, i) for i in present},
    )


def campaign(opening, wide):
    answer = {}
    for family, arm in (
        ("gravity", "blank"),
        ("gravity", "direct"),
        ("gravity", "C3"),
        ("optical", -1),
        ("optical", 1),
    ):
        width = (18 if wide else 14) if family == "gravity" else (4 if wide else 3)
        original = opening(family, arm, width)
        shots = {str(i): shot(original, i) for i in (1, 2, 3)}
        for mode in ("undriven", "motor-only", "vacant", "unretired", "wait"):
            shots[mode] = shot(original, 3, mode)
        for priority in ("first", "last"):
            shots[priority] = shot(original, 3, priority=priority)
        if family == "gravity":
            shots["natural"] = shot(original, 0)
        prefix = original["bytes"]
        answer[f"{family}/{arm}"] = dict(
            prefix=prefix.hex() if isinstance(prefix, bytes) else prefix,
            path=original["path"],
            sites=original["sites"],
            motor=original["motor"],
            shots=shots,
        )
    return answer


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    open_cut = OPENINGS["opening"]
    narrow, wide = (campaign(open_cut, flag) for flag in (False, True))
    assert narrow == wide
    archive = HERE / "books.json.gz"
    raw = json.dumps(wide, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(archive.read_bytes()) == raw
    print("Both Level 202 collars give identical signed local books and withdrawals.")
