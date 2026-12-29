"""Gate one guide launch on a funded side motor and retain both local books."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
Settlement, View, FIELDS, native = (
    BASE[k] for k in ("Settlement", "View", "FIELDS", "native")
)
MOTOR_FUNDS = 75


def measure(mesh, opening, science, source, motor, watch, rate, lookup):
    prepared = np.zeros_like(mesh.stock)
    prepared[science] = 1
    prepared[motor] = 1 + MOTOR_FUNDS
    if source is not None:
        prepared[source] += 1
    b = Settlement(replace(mesh, stock=prepared, hand=opening))
    b.stock[motor] -= MOTOR_FUNDS
    if source is not None:
        b.stock[source] -= 1
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))

    def pay(payer_word):
        script = np.asarray(payer_word, dtype=np.int32)
        assert (
            native().mounted(
                ctypes.byref(view),
                mesh.sink,
                mesh.bea,
                b.front.shape[1],
                script.ctypes.data,
                len(script),
            )
            == 0
        )

    pay([-(motor + 1), MOTOR_FUNDS, motor])
    assert b.credit[watch] == 1 and b.debit[watch] == 0
    assert not (b.credit[science] + b.debit[science]).any()
    if source is not None:
        pay([-(source + 1), 1])
    # Clock permissions are unchanged by a capture. The single science
    # surplus gets one service opportunity per round until it arrives.
    budget = MOTOR_FUNDS - 1
    while budget:
        ready = np.flatnonzero(b.stock[science] > 1)
        if not len(ready):
            pay([motor] * budget)
            break
        (i,) = ready
        n = min(rate, budget)
        pay([science[i], *([motor] * n)])
        budget -= n
    assert np.all(b.stock[science] == 1) and b.debit[motor] == MOTOR_FUNDS
    assert b.stock[motor] == 1 and b.hand[motor] == opening[motor]
    assert not b.debit[watch] and not b.stock[mesh.sink]
    written = np.flatnonzero(b.debit + b.credit)
    assert all(int(u) in lookup for u in written)
    raw = tuple((lookup[int(u)], b.words(u).tobytes().hex()) for u in written)
    return raw, b.hand


def acquire(level):
    d = json.load(gzip.open(HERE.parent / f"level{level}.json.gz"))
    mesh = BASE["prepare"](level, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    roster = d["sites"].copy()
    strip = roster[:31]
    guide = strip + [roster[d["sides"][i][0]] for i in (11, 19)]
    watch = roster[d["sides"][15][0]]
    exits = {int(v) for u in guide for v in mesh.near[u]} - set(guide)
    motor = next(
        int(u)
        for u in sorted(mesh.near[watch])
        if u not in exits | set(guide)
        and set(mesh.near[u]).isdisjoint([*guide, mesh.sink])
    )
    for u in (motor, *mesh.near[motor]):
        if int(u) not in roster:
            roster.append(int(u))
    idx = {u: i for i, u in enumerate(roster)}
    chart = [
        [
            [idx.get(int(v)) for v in mesh.near[u]],
            [idx.get(int(v)) for v in mesh.priority[u] if v >= 0],
        ]
        for u in roster
    ]
    initial = np.zeros_like(mesh.hand)
    initial[d["sites"]] = d["hands"]
    initial[motor] = list(mesh.near[motor]).index(watch)
    pool = {}
    arms = {}
    raw, _ = measure(mesh, initial, guide, None, motor, watch, 3, idx)
    blank = pool.setdefault(raw, len(pool))
    for order, rate in (("original", 3), ("original", 1), ("center_first", 3)):
        for label in ("flat", "bid+0"):
            case = d["cases"]["4/" + label]
            indices = list(range(31))
            if order == "center_first":
                indices.remove(15)
                indices.insert(0, 15)
            hands = initial.copy()
            flights = []
            for i in indices:
                for _ in range(case["grants"][i]):
                    raw, hands = measure(
                        mesh, hands, guide, strip[i], motor, watch, rate, idx
                    )
                    flights.append(pool.setdefault(raw, len(pool)))
            assert np.array_equal(hands[guide], initial[guide])
            arms[f"{order}/{rate}/{label}"] = flights
    return dict(
        roster=roster,
        chart=chart,
        active=[idx[u] for u in guide],
        watch=idx[watch],
        motor=idx[motor],
        motor_funds=MOTOR_FUNDS,
        books=list(pool),
        blank=blank,
        arms=arms,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for level in (3, 202):
        dst = HERE / f"level{level}.json.gz"
        raw = json.dumps(acquire(level), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not dst.exists():
            with dst.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(dst.read_bytes())
        print("Reproduced level", level, flush=True)
