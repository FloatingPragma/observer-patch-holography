"""Read the two prices at 103 and bound the entropy of their receiving sector."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import chain
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
mixed = run_path(str(HERE.parent / "mixed.py"))
source = mixed["source"]
ROUTES = ((3, 8, 19, 6, 17, 28, 49, 72, 103), (6, 17, 28, 49, 72, 103))


def payments(frame, roster):
    """Pair every in-window payment by peer and payload, including side exits."""
    sends, receives = defaultdict(list), defaultdict(list)
    for home, tape in frame.items():
        for w in bytes.fromhex(tape):
            op = w & 7
            if op < 3:
                sends[int(home), roster[home]["near"][op]].append(w >> 3)
            else:
                receives[roster[home]["priority"][op - 3], int(home)].append(w >> 3)
    assert sends == receives
    return sends


def ratio(u, b):
    return Fraction(u**u * b**b, (u - 5) ** (u - 5) * (b + 5) ** (b + 5))


def run():
    data = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    roster = data["roster"]
    atoms, _, _ = source["acquire_menu"]()["annulus"]
    p = Counter()
    for m, gate in atoms:
        p[m] += source["GATES"][gate][0]
    assert sum(p.values()) == 1536
    assert [(m, g) for m, g in atoms if g in ("peer-stamp", "receipt/1")] == [
        (8, "peer-stamp"),
        (10, "receipt/1"),
    ]
    u = source["GATES"]["peer-stamp"][0]
    early = source["FINE"]["load"](mixed["BOUNDARY"] / "short.json.gz")
    classes = defaultdict(list)
    for m in range(16):
        row = data["cases"][str(m)]
        assert row["early103"] == early[str(m)]["early103"] in ("", "fd")
        bit = bool(row["early103"])
        assert row["pooled"] == 7 and row["mark103"][1] - row["mark103"][0] == bit
        tasks = []
        for h, peer in ((3, 8), (6, 1)):
            contacts = row["tasks"][str(h)]["contacts"]
            order = []
            for payee, debit, credit in contacts:
                assert debit & 7 < 3 <= credit & 7 < 6
                assert roster[str(h)]["near"][debit & 7] == payee
                assert roster[str(payee)]["priority"][(credit & 7) - 3] == h
                assert debit >> 3 == credit >> 3
                order.append(payee)
            assert sorted(order) == sorted(roster[str(h)]["near"])
            tasks.append(order.index(peer) + 1)
        matched = {}
        for mode, books in row["modes"].items():
            total = Counter()
            got = []
            end = row["mark103"][1]
            for j, (frame, (start, stop)) in enumerate(
                zip(books["frames"], books["cuts103"], strict=True)
            ):
                sends = payments(frame, roster)
                total.update(
                    (edge, payload)
                    for edge, tickets in sends.items()
                    for payload in tickets
                )
                assert start == end and stop - start == len(bytes.fromhex(frame["103"]))
                end = stop
                path = ROUTES[j // 2]
                assert set(h for h, _ in sends) == set(path[:-1])
                symbol = stop - start
                assert all(
                    len(sends[h, v]) == symbol
                    for h in path[:-1]
                    for v in roster[str(h)]["near"]
                )
                local = bytes.fromhex(frame["103"])
                assert all(
                    (w & 7) == 3 + roster["103"]["priority"].index(72) for w in local
                )
                got.append(symbol)
            ledger = dict(books["funding103"])
            assert ledger[row["mark103"][0]][0] == 2
            assert ledger[row["mark103"][1]][-2:] == [3, 12]
            assert all(ledger[cut[0]][-1] == 12 for cut in books["cuts103"])
            assert ledger[end][-1] == 1
            assert got[0] + got[1] == got[2] + got[3] == 4
            assert got[::2] == (tasks if mode == "paid" else [1, 1])
            matched[mode] = total
        assert matched["paid"] == matched["constant"]
        classes[(bit, *tasks)].append(m)
    assert len(classes) == 10
    winner = next(reading for reading, masks in classes.items() if 10 in masks)
    assert winner == (True, 2, 1) and classes[winner] == [10]
    settings = {}
    for name, fields in (
        ("bit", (0,)),
        ("with3", (0, 1)),
        ("with6", (0, 2)),
        ("all", (0, 1, 2)),
    ):
        masks = sorted(
            chain.from_iterable(
                ms
                for row, ms in classes.items()
                if all(row[i] == winner[i] for i in fields)
            )
        )
        b = sum(p[m] for m in masks)
        assert 8 not in masks
        bound = ratio(u, b)
        with localcontext() as ctx:
            ctx.prec = 40
            bits = (Decimal(bound.numerator).ln() - Decimal(bound.denominator).ln()) / (
                5 * Decimal(2).ln()
            )
        settings[name] = dict(
            placements=masks, pre=b, post=b + 5, thresholdBits=str(round(bits, 10))
        )
    assert [row["pre"] for row in settings.values()] == [192, 99, 12, 9]
    sharp = ratio(u, 9)
    assert 32**5 < sharp < 64**5
    after_five = sharp / 32**5
    low = mixed["certify"](
        after_five.numerator, after_five.denominator, sum(p.values())
    )
    assert Fraction("0.00144747195") < low[0] < low[1] < Fraction("0.00144747196")
    return dict(
        sourceWindows=16,
        pooledArrivals=7,
        namedTaskPrograms=32,
        threeGrantTasks=2 * 32,
        bilateralFrames=4 * 32,
        classes=[
            dict(
                receipt=int(row[0]),
                price3=row[1],
                price6=row[2],
                placements=ms,
                before=sum(p[m] for m in ms),
                after=sum(p[m] for m in ms) + 5 * ((10 in ms) - (8 in ms)),
            )
            for row, ms in sorted(classes.items())
        ],
        observing=settings,
        fiveBitLowerGainNats=source["CAPACITY"]["show"](low, 10**11),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(result)
    assert target.read_text() == result
    print(
        "Matched every named payment, the constant control, all receiving-sector counts and the five-bit margin."
    )
