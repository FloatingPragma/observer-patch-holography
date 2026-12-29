"""Read a saturated common output on all zero-to-three-deposit preparations."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "confinement/junction/acquire.py"))
S = LAB["LAB"]
GATES = (0, 8, 16)
HUB, OUT, CLOSE = 5, 0, 3


def stamp(b):
    return b.credit + b.debit


def run(reverse):
    base = S["prepare"](0, placement=1, seed=1879, stock=1, reverse_priority=reverse)
    doors = S["station_map"](base)
    assert set(doors[HUB]) == set(GATES) and OUT in doors[CLOSE]
    senders = tuple(
        min(
            u
            for u in doors[g]
            if u not in (HUB, CLOSE) and len(set(doors[u]) & set(GATES)) == 1
        )
        for g in GATES
    )
    assert len(set(senders)) == 3
    hand = base.hand.copy()
    for site in GATES:
        hand[site] = doors[site].index(HUB)
    hand[HUB] = doors[HUB].index(OUT)
    cold = S["Settlement"](replace(base, hand=hand, mask=base.mask * 0)).advance()
    assert not stamp(cold).any()
    shots = {}
    for doses in product(range(4), repeat=3):
        if sum(doses) > 3:
            continue
        bank = LAB["funded"](cold, {u: 3 * n for u, n in zip(senders, doses)})
        for u, n in zip(senders, doses):
            S["pay"](bank, u, 3 * n)
        prep = S["records"](bank, stamp(cold))
        panels = {}
        for switches in product(range(2), repeat=3):
            trial = LAB["funded"](bank, {CLOSE: 3})
            start = stamp(trial)
            for gate, opened in zip(GATES, switches):
                if opened:
                    assert S["mounted"](trial, gate) in (0, 8)
            entering = S["records"](trial, start)
            mark = stamp(trial)
            assert S["mounted"](trial, HUB) in (0, 8)
            S["pay"](trial, CLOSE, 3)
            panels["".join(map(str, switches))] = dict(
                capture=entering,
                answer=S["records"](trial, mark),
                marks=[int(mark[OUT]), int(stamp(trial)[OUT])],
            )
        shots["".join(map(str, doses))] = dict(prep=prep, settings=panels)
    return dict(
        doors=doors, priority=base.priority[:38].tolist(), senders=senders, shots=shots
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(
        [run(False), run(True)], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced every source dose and all eight shutters on both priorities.")
