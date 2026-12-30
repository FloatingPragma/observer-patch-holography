"""Run the stopped drives on native v0.1. No table of predicted turns here."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
SMALL = run_path(str(HERE.parent / "levels/read.py"))
sys.path.insert(0, str(HERE.parents[5]))
from engine import FIELDS, Settlement, View, native, prepare  # noqa: E402

TOUR = (HERE / "PLAN.md").read_text(encoding="utf-8").split("```text\n")[1].splitlines()[0]
PANELS = (0, 1, 2, 5)


def mount(width):
    if width:
        mesh, ids, stock = LAB["apparatus"](width)
        ring, rim = LAB["RING"], LAB["RIM"]
        pilots = (32670723, 33358338, 33363971, 32676866)
    else:
        _, ring, rim, _, _ = SMALL["mounting"]()
        mesh = prepare(1, placement=1, stock=1)
        ids = {i: i for i in range(mesh.sink)}
        stock = np.zeros_like(mesh.stock)
        stock[list(ring)] = 1
        pilots = (22, 45, 56, 31)
    names = {i: u for u, i in ids.items()}
    ring, rim, pilots = ([ids[u] for u in g] for g in (ring, rim, pilots))
    hand = np.zeros_like(mesh.hand)
    for i, u in enumerate(ring):
        hand[u] = list(mesh.near[u]).index(ring[i-1])
        hand[rim[i]] = (list(mesh.near[rim[i]]).index(u) + 1) % 3
    stock[pilots] = 1
    mesh = replace(mesh, hand=hand, mask=np.zeros_like(mesh.mask), stock=stock)
    return mesh, names, ring, rim, pilots


def record(width, challenges=None):
    mesh, names, ring, rim, pilots = mount(width)
    roster = {}
    outside = {int(v) for u in pilots for v in mesh.near[u]}
    assert len(outside) == 12 and outside.intersection(rim) == {rim[i] for i in PANELS}
    passive = sorted(outside.union(rim))
    assert set(passive).isdisjoint(ring + pilots)

    def series(script, absorb=True, cadence=((1,) * 4,) * 7):
        # Extend only the storage for later tickets. Charge each question at its cut.
        bank = Settlement(mesh).advance()
        assert bank.settled and not (bank.debit + bank.credit).any()
        capacity = np.full(mesh.sink + 1, 2048, dtype=np.int64)
        capacity[ring + passive + pilots] = 65536
        bank.start = np.r_[np.int64(0), capacity.cumsum()]
        bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
        bank.front = np.zeros((2, 65536), dtype=np.int64)
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        marks, grants, stored = [], 0, 0

        def ask(u, amount=1):
            nonlocal grants, stored
            bank.stock[u] += amount
            grants += amount
            bank.progress[1] = 0
            error = native().advance(
                ctypes.byref(view), mesh.sink, mesh.bea, bank.front.shape[1],
                int(width == 5), -1,
            )
            assert not error and bank.settled, (error, len(marks), grants)
            if absorb:
                # The external laboratory withdraws only paid units after clearance.
                assert not bank.debit[passive].any()
                assert int(bank.stock[passive].sum()) == amount
                bank.stock[passive] = 0
                stored += amount

        def mark(index):
            if absorb:
                for u, count in zip(pilots, cadence[index], strict=True):
                    for _ in range(count):
                        ask(u, 3)

        def survey():
            mark(0)
            for index, u in enumerate(ring, start=1):
                ask(u)
                mark(index)

        def last_out(i):
            u = ring[i]
            last = next(int(d) for d in reversed(bank.words(u)) if d < 3)
            return mesh.near[u, last] == rim[i]

        survey()
        for step in script:
            if isinstance(step, str):
                for cost in range(1, 41):
                    ask(ring[2 if step == "A" else 5])
                    if all(last_out(i) for i in (0, 1, 3)):
                        break
                else:
                    raise AssertionError("No stopping report within 40 flights")
                marks.append(cost)
            else:
                for i in step:
                    ask(ring[i])
            survey()

        assert int(mesh.stock.sum()) + grants == int(bank.stock.sum()) + stored
        collected = int(bank.stock[mesh.sink])
        if absorb:
            assert np.array_equal(bank.stock, mesh.stock)
        books = {}
        for u in np.flatnonzero(bank.credit + bank.debit):
            label = names[u]
            out = [names.get(v) for v in mesh.near[u]]
            priority = [names[v] if v >= 0 else None for v in mesh.priority[u]]
            chart = [out, priority, int(mesh.hand[u])]
            assert roster.setdefault(label, chart) == chart
            books[label] = bank.words(u).tobytes().hex()
        return dict(costs=marks, books=books, collected=collected)

    if challenges is not None:
        cases = {
            label: series(script, cadence=marks)
            for label, (script, marks) in challenges.items()
        }
    else:
        cases = {"tour": series((TOUR + "A") * 5)}
        for seq, u, v in (("AB", 2, 5), ("BA", 5, 2)):
            cases[seq] = series(seq)
            cases[seq + "-fixed"] = series([[v] + [u] * 10])
            cases[seq + "-free"] = series([[u] * 10 + [v]], absorb=False)
    return dict(
        ring=[names[i] for i in ring], rim=[names[i] for i in rim],
        pilots=[names[i] for i in pilots], roster=roster, cases=cases,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for width in (0, 4, 5):
        data[width] = record(width)
        print("Completed", width or "whole Level 1", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All three continuous banks and controls reproduced.")
