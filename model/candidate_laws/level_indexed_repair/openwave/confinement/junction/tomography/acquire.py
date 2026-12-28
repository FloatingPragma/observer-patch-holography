"""Execute the selected closed and open routes, and a matched held-grant control for each."""
import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DESIGN = runpy.run_path(str(HERE / "design.py"))
NATIVE = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB = NATIVE["LAB"]


def exposure(geometry, doors, route, held):
    start, end = route[0], route[-1]
    hands = geometry.hand.copy()
    for u, v in zip(route, route[1:]):
        hands[u] = doors[u].index(v)
    if start == end:
        # Returning to its initial station has advanced that hand once.
        if held:
            hands[end] = (int(hands[end]) + 1) % 3
    else:
        hands[end] = next(k for k, v in enumerate(doors[end]) if v in NATIVE["SITES"])
    bank = LAB["Settlement"](replace(geometry, hand=hands, mask=geometry.mask*0))
    bank.advance()
    assert not (bank.debit + bank.credit).any()
    bank = NATIVE["funded"](bank, {end if held else start: 1})
    before = bank.debit + bank.credit
    if not held:
        for u in route[:-1]:
            LAB["pay"](bank, u)
    travel = LAB["records"](bank, before)
    cut = bank.credit + bank.debit
    LAB["pay"](bank, end)
    assert LAB["mounted"](bank, end) == 8
    return {"travel": travel, "withdrawal": LAB["records"](bank, cut)}


def acquire(reverse, routes):
    geometry = LAB["prepare"](0, placement=1, seed=1879, stock=1, reverse_priority=reverse)
    doors = LAB["station_map"](geometry)
    result = []
    for path in routes:
        orientations = []
        for route in (path, tuple(reversed(path))):
            orientations.append({mode: exposure(geometry, doors, route, mode=="held")
                                 for mode in ("sent", "held")})
        result.append(orientations)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    _, loops, split, _ = DESIGN["programme"]()
    routes = [*loops, *((u,v) for u, neighbours in split.items() for v in neighbours)]
    books = {p: acquire(p == "reversed", routes) for p in ("ordinary", "reversed")}
    raw = json.dumps(books, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched every circuit, one-link route, reverse route and parked withdrawal.")
