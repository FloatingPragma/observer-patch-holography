"""Deliver every deposit through one ordinary inlet before opening its two gates."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "quiet/acquire.py"))["S"]
SOURCE, FIRST, SECOND, RECEIVER, PILOT = 25, 8, 5, 16, 19


def stamp(bank):
    return bank.credit + bank.debit


def opening(base, doors, a, b, residents):
    hand, stock = base.hand.copy(), base.stock.copy()
    hand[FIRST] = (doors[FIRST].index(SECOND) - (a - 1)) % 3
    hand[SECOND] = (doors[SECOND].index(RECEIVER) - (b - 1)) % 3
    stock[FIRST], stock[SECOND] = residents
    bank = LAB["Settlement"](replace(base, hand=hand, stock=stock, mask=base.mask * 0))
    bank.advance()
    assert not stamp(bank).any()
    return bank


def fund(bank, grants):
    child = LAB["reserve"](bank, grants)
    LAB["admit"](child, grants, limit=0)
    return child


def paid(bank, station, count):
    before = stamp(bank)
    LAB["pay"](bank, station, count)
    return LAB["records"](bank, before)


def drain(bank, stations):
    """One payment opportunity per eligible station per pass, until all refuse."""
    before = stamp(bank)
    while True:
        statuses = [LAB["mounted"](bank, station) for station in stations]
        if any(status not in (0, 8) for status in statuses):
            raise RuntimeError(f"Unexpected native statuses for {stations}: {statuses}")
        if all(status == 8 for status in statuses):
            return LAB["records"](bank, before)


def calibration(base, doors):
    result = {"first": {}, "second": {}}
    for name, station in [("first", FIRST), ("second", SECOND)]:
        for position in (1, 2, 3):
            a, b = (position, 1) if station == FIRST else (1, position)
            blank = opening(base, doors, a, b, (1, 1))
            bank = fund(blank, {station: 3})
            result[name][str(position)] = paid(bank, station, 3)
    return result


def shot(blank, a, b, residents, n):
    # No grant or permission is issued to either gate during the loading.
    bank = fund(blank, {SOURCE: 3 * n, PILOT: 6})
    prep = paid(bank, SOURCE, 3 * n)
    opened = paid(bank, PILOT, 3)
    result = {
        "a": a,
        "b": b,
        "n": n,
        "resident": list(residents),
        "prep": prep,
        "open": opened,
    }
    if residents == (1, 1):
        branches = {}
        for key, order in [
            ("firstThenSecond", (FIRST, SECOND)),
            ("secondThenFirst", (SECOND, FIRST)),
        ]:
            trial = LAB["reserve"](bank, {})
            branches[key] = {
                "service": drain(trial, order),
                "close": paid(trial, PILOT, 3),
            }
        result["feedback"] = branches
    result["first"] = drain(bank, (FIRST,))
    # The first gate and all unused outlets retain any later refunds.
    result["second"] = drain(bank, (SECOND,))
    result["close"] = paid(bank, PILOT, 3)
    return result


def panel(reverse):
    base = LAB["prepare"](0, placement=1, seed=1879, stock=1, reverse_priority=reverse)
    doors = LAB["station_map"](base)
    assert [doors[u] for u in (SOURCE, FIRST, SECOND, PILOT)] == [
        [26, 32, 8],
        [5, 25, 7],
        [0, 16, 8],
        [10, 30, 16],
    ]
    shots = []
    for a, b, residents in product(
        range(1, 4), range(1, 4), [(1, 1), (0, 1), (1, 0), (0, 0)]
    ):
        blank = opening(base, doors, a, b, residents)
        for n in range(11):
            shots.append(shot(blank, a, b, residents, n))
    return {
        "reverse": reverse,
        "doors": doors,
        "priority": base.priority[:38].tolist(),
        "calibration": calibration(base, doors),
        "shots": shots,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for the acquisition.")
    book = {
        "version": 1,
        "sites": {
            "source": SOURCE,
            "first": FIRST,
            "second": SECOND,
            "receiver": RECEIVER,
            "pilot": PILOT,
        },
        "panels": [panel(False), panel(True)],
    }
    serial = json.dumps(book, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(serial, compresslevel=9, mtime=0))
    if gzip.decompress(path.read_bytes()) != serial:
        raise RuntimeError(
            "Native acquisition differs from the archived notebook bytes."
        )
    print("Reproduced 792 staged releases and 396 coupled releases on the same inputs.")
