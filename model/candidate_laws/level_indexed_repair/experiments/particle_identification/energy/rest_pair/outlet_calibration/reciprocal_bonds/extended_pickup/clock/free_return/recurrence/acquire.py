"""Reproduce the original weighed opening, buy the stated doors and release it."""

from ctypes import byref
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "acquire.py"))
SOURCE, LAB = ORIGINAL["SOURCE"], ORIGINAL["LAB"]
N, K = ORIGINAL["N"], ORIGINAL["K"]
B, Z, F, G = 32674330, 32674332, 32674307, 32674317
SIDES = ((B, N), (Z, N), (F, K), (G, K))


def copy(bank):
    meter = LAB["METER"]
    return meter["Lab"](
        meter["clone"](bank.b, bank.ids, space=128, roster=bank.ids), bank.ids
    )


def survey(bank):
    rows = []
    for u in (N, K, B, Z, F, G):
        fork = copy(bank)
        fork.funds(u, 2)
        fork.command([fork.ids[u]])
        rows.append(fork.ticket(u))
    return rows


def release(source, retain, align, hold, reverse):
    bank = copy(source)
    b = bank.b
    start = LAB["current"](bank)
    if hold:
        bank.park(N)
    jobs = []
    for u in (Z, F):
        assert b.stock[bank.ids[u]] == 0
        bank.funds(u, 1)
    # Buy each indicated turn on the occupied apparatus and park its signed output.
    bank.face(K, N, jobs)
    for u, v in SIDES if align else ():
        bank.face(u, v, jobs)
    for u in (Z, F):
        if u not in retain:
            bank.park(u)
    before = LAB["current"](bank)
    setup = bank.pages(start)
    stocks, hands, debits = b.stock.copy(), b.hand.copy(), b.sent.copy()
    initial = {
        bank.names[int(i)]: [int(stocks[i]), int(hands[i])]
        for i in np.flatnonzero(stocks[:-1])
    }
    cuts = {bank.names[int(i)]: int(before[i]) for i in np.flatnonzero(before[:-1])}
    probes = survey(bank)
    expected = (
        LAB["P"]
        .Settlement(
            replace(b.a, stock=stocks.copy(), hand=hands.copy(), mask=b.mask.copy())
        )
        .expected
    )
    b.progress[1] = 0
    assert (
        bank.engine.advance(
            byref(bank.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert int(b.progress[1]) == 2
    for measured, reference in zip(
        (b.stock, b.hand, b.sent - debits), expected, strict=True
    ):
        assert np.array_equal(measured, reference)
    return dict(
        jobs=jobs,
        setup=setup,
        survey=probes,
        cuts=cuts,
        residents=initial,
        sink=int(stocks[-1]),
        books=bank.pages(before),
        end={bank.names[int(i)]: int(b.stock[i]) for i in np.flatnonzero(b.stock[:-1])},
        end_sink=int(b.stock[-1]),
    )


def panel(width, priority, reverse, old, previous):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    runs = {}
    for arm, kind, load in (
        ("flight", "flight", "B"),
        ("blank", "flight", ""),
        ("local", "local", "B"),
    ):
        bank, capture = LAB["restored"](base, ids, kind, load)
        source = SOURCE["copy"](bank)
        pred = old["singles"][arm]
        assert capture == pred["capture"] and SOURCE["survey"](source) == pred["start"]
        for u in old["fill"]:
            source.funds(u, 1)
        assert (
            SOURCE["settle"](source, reverse) == pred["paid"]
            and SOURCE["survey"](source) == pred["final"]
        )
        for case, retain, align, hold in (
            ("both", (Z, F), True, False),
            ("without_z", (F,), True, False),
            ("without_f", (Z,), True, False),
            ("neither", (), True, False),
            ("side_doors_as_found", (Z, F), False, False),
            ("withheld", (Z, F), True, True),
        ):
            if arm != "flight" and case != "both":
                continue
            runs[f"{arm}/{case}"] = release(source, retain, align, hold, reverse)
            if case == "side_doors_as_found":
                assert (
                    runs[f"{arm}/{case}"]["setup"]
                    == previous["runs"][f"{arm}/0/1"]["setup"]
                )
    return runs


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    load = SOURCE["READ"]["load"]
    old, previous = (
        load(HERE.parents[2] / "books.json.gz"),
        load(HERE.parent / "books.json.gz"),
    )
    data = {k: panel(*map(int, k.split("/")), old[k], previous[k]) for k in sorted(old)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 64 whole-collar continuations.")


if __name__ == "__main__":
    main()
