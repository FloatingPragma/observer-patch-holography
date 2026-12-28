"""Acquire all pair ranges and an independent closed-cycle work control."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
NATIVE = runpy.run_path(str(HERE / "acquire.py"))
LAB = NATIVE["LAB"]
GATE = NATIVE["GATE"]
SITES = NATIVE["SITES"]
RING = (5, 0, 3, 6, 9, 24, 27, 16)


def loop(geometry, doors, route):
    hand = geometry.hand.copy()
    for u, v in zip(route, (*route[1:], GATE)):
        hand[u] = doors[u].index(v)
    initial = LAB["Settlement"](replace(geometry, hand=hand, mask=geometry.mask * 0))
    initial.advance()
    assert not (initial.credit + initial.debit).any()
    bank = NATIVE["funded"](initial, {GATE: 1})
    for u in route:
        LAB["pay"](bank, u)
    exposure = LAB["records"](bank, initial.credit + initial.debit)
    cut = bank.credit + bank.debit
    LAB["pay"](bank, GATE)
    assert LAB["mounted"](bank, GATE) == 8
    return {"arrival": exposure, "withdrawal": LAB["records"](bank, cut)}


def acquire(reverse):
    geometry = LAB["prepare"](
        0, placement=1, seed=1879, stock=1, reverse_priority=reverse
    )
    doors = LAB["station_map"](geometry)
    base = NATIVE["opening"](geometry, doors, GATE)
    order = list(reversed(SITES)) if reverse else list(SITES)
    pairs = {
        str(u): NATIVE["expose"](base, (u,), GATE, order, "full")
        for u in SITES
        if u != GATE
    }
    return {
        "pairs": pairs,
        "loops": {
            name: loop(geometry, doors, route)
            for name, route in (("held", ()), ("backtrack", (5, 0)), ("cycle", RING))
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(
        {k: acquire(k == "reversed") for k in ("ordinary", "reversed")},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "scale-books.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 74 distances and six calibrated loop/withdrawal controls reproduced.")
