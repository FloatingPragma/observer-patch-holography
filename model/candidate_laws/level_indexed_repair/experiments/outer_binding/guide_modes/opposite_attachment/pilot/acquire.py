"""Keep one funded motor and two consecutive source admissions on one native bank."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
G = LAB["BASE"]
N = 36
RUNS = {
    "early": ((1, 7), 1),
    "later": ((1, 12), 1),
    "slower": ((1, 7), 3),
    "miss_only": ((1,), 1),
    "second_only": ((7,), 1),
    "blank": ((), 1),
}


def pay(b, u):
    view = G["View"](*(getattr(b, k).ctypes.data for k in G["FIELDS"]))
    script = np.array([u], dtype=np.int32)
    return G["native"]().mounted(
        ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], script.ctypes.data, 1
    )


def pages(b, cut):
    return {
        str(int(u)): b.words(int(u))[cut[u] :].tobytes().hex()
        for u in np.flatnonzero(b.credit + b.debit - cut)
    }


def price(parent, target, size):
    b = G["reserve"](parent, {})
    cut = b.credit + b.debit
    refused = []
    for i in range(size):
        status = pay(b, target)
        if status == 8:
            refused.append(i)
            G["advance_reserved"](b, {target: 1}, limit=0)
            status = pay(b, target)
        assert status == 0
    return {"refused": refused, "sale": pages(b, cut)}


def acquire():
    d = LAB["FORECAST"]["books"](202)
    late = json.loads((HERE.parent / "late.json").read_text())["202"]
    mesh = G["prepare"](202, placement=1)
    sites = d["sites"]
    source, target, motor = (sites[i] for i in (21, 9, 8))
    science = [sites[i] for i in [*range(10, 31), d["sides"][21][0]]]
    assert not set(mesh.near[motor]).intersection(science)
    assert target in mesh.near[motor] and not any(
        motor in mesh.near[u] for u in science
    )
    hand = np.zeros_like(mesh.hand)
    hand[sites] = late["hands"][:-1]
    hand[motor] = list(mesh.near[motor]).index(target)
    opening = np.zeros_like(mesh.stock)
    opening[science] = opening[motor] = 1
    cases = {}
    roster = set()
    for name, (marks, rate) in RUNS.items():
        # Allocation includes all future grants. They enter the live bank only at
        # the scheduled offer. One extra at the buyer is reserved for a refusal.
        cold = G["Settlement"](
            replace(mesh, stock=opening, hand=hand, mask=np.zeros_like(mesh.mask))
        ).advance()
        b = G["reserve"](cold, {motor: 3 * N, source: len(marks), target: 1})
        G["advance_reserved"](b, {motor: 3 * N}, limit=0)
        cut = b.credit + b.debit
        admissions = []
        bids = {}
        for step in range(3 * N):
            assert pay(b, motor) == 0
            if step % 3 == 0 and 1 + step // 3 in (12, 17, 21):
                bids[str(1 + step // 3)] = price(b, target, 1 + step // 3)
            if step % 3 == 0 and 1 + step // 3 in marks:
                assert max(b.stock[science]) == 1
                admissions.append(
                    [int(b.debit[motor]), int(b.credit[source] + b.debit[source])]
                )
                G["advance_reserved"](b, {source: 1}, limit=0)
            if step % rate == 0:
                ready = [u for u in science if b.stock[u] > 1]
                if ready:
                    (payer,) = ready
                    assert pay(b, payer) == 0
        assert all(b.stock[u] == 1 for u in science) and b.stock[motor] == 1
        science_books = pages(b, cut)
        final = price(b, target, N)
        cases[name] = dict(
            marks=list(marks),
            rate=rate,
            admissions=admissions,
            books=science_books,
            bids=bids,
            **final,
        )
        for books in (science_books, final["sale"]):
            roster.update(map(int, books))
    chart = {u: [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in roster}
    return dict(
        cases=cases, chart=chart, source=source, target=target, motor=motor, marks=N
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions; --record creates a missing archive.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced all six continuous native pilot books.")
