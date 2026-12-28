"""Measure two differences against one continuing resident on the native service."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "scattering/acquire.py"))
REF, FIRST, SECOND, READ = 8, 0, 16, 5
PARTS = (REF, FIRST, SECOND)


def admit_and_hold(bank, grants):
    LAB["admit"](bank, grants, limit=0)


def funded_copy(parent, grants):
    bank = LAB["reserve"](parent, grants)
    admit_and_hold(bank, grants)
    return bank


def compare(parent, sample, marker):
    grants = {REF: 3, sample: 3, marker: 9, READ: 2}
    bank = LAB["reserve"](parent, grants)
    admit_and_hold(bank, {**grants, READ: 1})
    before = bank.credit + bank.debit
    for _ in range(3):
        LAB["pay"](bank, REF)
        LAB["pay"](bank, sample)
        LAB["pay"](bank, marker, 3)
    end = bank.credit + bank.debit
    admit_and_hold(bank, {READ: 1})
    marks = [int(before[READ]), int(end[READ])]
    assert all(bank.funding_log[READ, cut][-1] == 1 for cut in marks)
    return bank, {"books": LAB["records"](bank, before), "marks": marks}


def collect(reverse):
    opening = LAB["prepare"](
        0, seed=1879, placement=1, stock=1, reverse_priority=reverse
    )
    doors = LAB["station_map"](opening)
    stock = LAB["np"].zeros_like(opening.stock)
    hand = opening.hand.copy()
    for site in PARTS:
        hand[site] = doors[site].index(READ)
        stock[site] = 1
    initial = LAB["Settlement"](
        replace(opening, stock=stock, hand=hand, mask=opening.mask * 0)
    )
    initial.advance()
    assert not (initial.debit + initial.credit).any()
    cases = {}
    for slots in product(range(3), repeat=3):
        turns = {site: -slot % 3 for site, slot in zip(PARTS, slots)}
        bank = funded_copy(initial, turns)
        for site in PARTS:
            LAB["pay"](bank, site, turns[site])
        prepared = LAB["records"](bank, initial.credit + initial.debit)
        after, first = compare(bank, FIRST, SECOND)
        second = []
        for extra in range(3):
            changed = funded_copy(after, {REF: extra})
            cut = changed.credit + changed.debit
            LAB["pay"](changed, REF, extra)
            control = LAB["records"](changed, cut)
            _, repeat = compare(changed, SECOND, FIRST)
            second.append({"turn": control, "scan": repeat})
        cases["".join(map(str, slots))] = {
            "prep": prepared,
            "first": first,
            "second": second,
        }
    return {"doors": doors, "priority": opening.priority[:38].tolist(), "cases": cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    records = {mode: collect(mode == "reversed") for mode in ("ordinary", "reversed")}
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced 54 first scans and 162 continuing scans at observer 5.")
