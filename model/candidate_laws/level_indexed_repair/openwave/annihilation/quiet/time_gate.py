"""Thin a single ordered input on a continuing gate and read 5's marked windows."""

import argparse
from dataclasses import replace
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SLOTS = tuple(product((0, 1), repeat=3))
SRC, GATE, OUT, DUMP, PILOT = 25, 8, 5, 7, 16


def tag(bits):
    return "".join(map(str, bits))


def acquire(reverse):
    lab = runpy.run_path(str(HERE / "acquire.py"))["S"]
    base = lab["prepare"](0, placement=1, seed=1879, stock=1, reverse_priority=reverse)
    doors = lab["station_map"](base)
    start = base.hand.copy()
    start[GATE] = doors[GATE].index(OUT)
    blank = lab["Settlement"](replace(base, hand=start, mask=base.mask * 0)).advance()
    cases = {}
    for fills, opens in product(SLOTS, repeat=2):
        capacity = {SRC: 3 * sum(fills), GATE: 6, PILOT: 18}
        bank = lab["reserve"](blank, capacity)
        lab["admit"](bank, {SRC: capacity[SRC], PILOT: 18}, limit=0)
        for filled, opened in zip(fills, opens, strict=True):
            previous = sum(b < 3 for b in bank.words(GATE))
            goal = doors[GATE].index(OUT if opened else DUMP)
            steps = (goal - start[GATE] - previous) % 3
            if steps:
                lab["admit"](bank, {GATE: int(steps)}, limit=0)
                lab["pay"](bank, GATE, int(steps))
            lab["pay"](bank, PILOT, 3)
            if filled:
                lab["pay"](bank, SRC, 3)
            status = lab["mounted"](bank, GATE)
            assert status in (0, 8)
            lab["pay"](bank, PILOT, 3)
        cases[tag(fills) + "/" + tag(opens)] = lab["records"](
            bank, blank.credit + blank.debit
        )
    return dict(doors=doors, priority=base.priority[:38].tolist(), cases=cases)


def verify(panels):
    check = runpy.run_path(str(HERE / "read.py"))["CHECK"]
    results = []
    for panel in panels:
        doors, priority = panel["doors"], panel["priority"]
        rows = {}
        assert len(panel["cases"]) == 64
        for fills in SLOTS:
            quiet = {}
            for opens in SLOTS:
                books = panel["cases"][tag(fills) + "/" + tag(opens)]
                edges = check(books, doors, priority)
                assert edges[SRC, GATE] == sum(fills) and edges[PILOT, OUT] == 6
                arrivals = bytes.fromhex(books[str(OUT)])
                assert all(b in (3, 4, 5) for b in arrivals)
                senders = [priority[OUT][b - 3] for b in arrivals]
                marks = [i for i, u in enumerate(senders) if u == PILOT]
                assert len(marks) == 6 and set(senders) <= {GATE, PILOT}
                windows = [
                    senders[a + 1 : b]
                    for a, b in zip(marks[::2], marks[1::2], strict=True)
                ]
                assert windows == [
                    [GATE] if f and o else [] for f, o in zip(fills, opens)
                ]
                quiet[opens] = int(not any(windows))
            n = sum(fills)
            half = Fraction(sum(quiet.values()), 8)
            quarter = Fraction(sum(3 ** sum(m) * v for m, v in quiet.items()), 64)
            assert half == Fraction(1, 2) ** n and quarter == Fraction(1, 4) ** n
            rows[tag(fills)] = [str(half), str(quarter)]
        results.append(rows)
    assert len(results) == 2 and results[0] == results[1]
    return results[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    path = HERE / "time-books.json.gz"
    if args.acquire:
        raw = json.dumps(
            [acquire(False), acquire(True)], sort_keys=True, separators=(",", ":")
        ).encode()
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    with gzip.open(path, "rt") as f:
        out = verify(json.load(f))
    print(
        "Verified three marked local windows on one inlet and one reporting contact in 128 releases.",
        out["111"],
    )
