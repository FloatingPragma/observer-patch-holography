"""Verify the common task price using both ends of the paid tickets."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read_books = runpy.run_path(str(HERE.parent / "read.py"))["read_books"]
CATCH = (33363981, 33363989, 33360900)
FIRST = (33363982, 33363990, 33360925)
ENDS = (33363979, 33364093, 33364071)
METER, PAYEE = 33364068, 33363979


def audit_task(row, roster, occupied):
    """Recover the receiver's first paid task and what enabled it on its own clock."""
    paid = {}
    for n, block in enumerate((row["collect"], *row["topups"])):
        local, _ = read_books(block, roster)
        if n == 0:
            for u, first in zip(CATCH, FIRST):
                if u in occupied:
                    assert local[u][0] == ("out", first, 0)
        meter_book = local.get(METER, [])
        issued = [k for k, event in enumerate(meter_book) if event[0] == "out"]
        if not issued:
            assert n < len(row["topups"])
        for kind, peer, tag in meter_book:
            assert tag == 0
            if kind == "in":
                paid[peer] = paid.get(peer, 0) + 1
                continue
            # Before this first issue a unit sent by the meter cannot have returned.
            assert peer == PAYEE and n == len(row["topups"])
            assert ("in", METER, 0) in local[PAYEE]
            assert all(v == 1 for v in paid.values())
            assert set(paid) <= {r for u, r in zip(CATCH, ENDS) if u in occupied}
            credit = sum(paid.values())
            assert n + credit == 2
            assert n == max(0, 2 - len(occupied))
            return n, credit
    raise AssertionError("The receiver never paid the registered task.")


def run():
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    with gzip.open(HERE.parent / "side_contact/books.json.gz") as stream:
        previous = json.load(stream)
    assert len(data["standards"]) == 16
    assert len(data["trials"]) == len(previous["exposures"]) == 384
    for row in data["standards"]:
        audit_task(row, data["rosters"][row["priority"]], row["deposits"])
    tally, pairs = Counter(), Counter()
    pattern = {}
    for row, source in zip(data["trials"], previous["exposures"], strict=True):
        menu = row["menu"]
        assert all(source[k] == v for k, v in menu.items())
        p, mode = menu["priority"], menu["mode"]
        # Each station counts its own grants, issues and receipts during the flight.
        # All new holdings must be visible at the three enrolled sites for this assay.
        balance = Counter()
        if menu["source"] is not None:
            balance[menu["source"]] += 1
        if mode in ("pilot", "joint", "scienceFirst", "pilotFirst"):
            balance[33363969] += 1
        if mode in ("task0", "task1"):
            balance[(33363992, 33363994)[int(mode[-1])]] += 1
        budget = sum(balance.values())
        for block in source["science"]:
            _, sends = read_books(block, previous["rosters"][p])
            for (u, v, tag), count in sends.items():
                assert tag == 0 and v // 2 % 257 != 139
                balance[u] -= count
                balance[v] += count
        assert all(n in (0, 1) and (not n or u in CATCH) for u, n in balance.items())
        occupied = [u for u in CATCH if balance[u]]
        assert len(occupied) == budget
        price, credit = audit_task(row, data["rosters"][p], occupied)
        assert credit == budget
        tally[budget, price] += 1
        if budget == 2:
            pairs[tuple(occupied)] += 1
            key = (
                menu["contact"],
                menu["right"],
                p,
                tuple(menu["bystanders"]),
                menu["source"],
            )
            assert pattern.setdefault(key, (tuple(occupied), price)) == (
                tuple(occupied),
                price,
            )
    assert tally == {(0, 2): 24, (1, 1): 144, (2, 0): 216}
    assert set(pairs) == {
        (CATCH[0], CATCH[1]),
        (CATCH[0], CATCH[2]),
        (CATCH[1], CATCH[2]),
    }
    return dict(
        task=[METER, PAYEE],
        directStandards=16,
        flightAndControlSettings=384,
        prices=[
            dict(inputs=k, extraMeterGrants=n, cases=v)
            for (k, n), v in sorted(tally.items())
        ],
        twoInputCaptures=[
            dict(captures=list(k), cases=v) for k, v in sorted(pairs.items())
        ],
        scheduleTriples=len(pattern),
        fixedCaptureTestGrants=3,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for verification.")
    report = run()
    target = HERE / "readings.json"
    if args.record and not target.exists():
        target.write_text(json.dumps(report, indent=2) + "\n")
    assert json.loads(target.read_text()) == report
    print(report)
