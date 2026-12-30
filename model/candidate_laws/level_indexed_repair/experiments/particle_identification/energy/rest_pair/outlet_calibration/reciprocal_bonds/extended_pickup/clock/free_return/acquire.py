"""Open the full ordinary scheduler after a genuine or replacement single capture."""

from ctypes import byref
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "acquire.py"))
LAB, N, K = SOURCE["LAB"], SOURCE["READ"]["N"], SOURCE["READ"]["K"]


def release(source, hold, align, reverse):
    meter = LAB["METER"]
    bank = meter["Lab"](
        meter["clone"](source.b, source.ids, space=128, roster=source.ids), source.ids
    )
    if hold:
        bank.park(N)
    prefix = LAB["current"](bank)
    if align:
        bank.funds(K, 2)
        for _ in range(2):
            bank.command([bank.ids[K]])
            recipient = bank.ticket(K)[1]
            assert recipient != N
            bank.park(recipient)
    setup = bank.pages(prefix)
    before = LAB["current"](bank)
    debit = bank.b.sent.copy()
    stock = bank.b.stock.copy()
    hand = bank.b.hand.copy()
    cuts = {
        str(bank.names[int(i)]): int(before[i]) for i in np.flatnonzero(before[:-1])
    }
    residents = {
        str(bank.names[int(i)]): [int(stock[i]), int(hand[i])]
        for i in np.flatnonzero(stock[:-1])
    }
    # Only the idle count is rearmed after the mounted preparation. Native
    # advance keeps the complete books, doors, balances, masks and service parity.
    b = bank.b
    expected = (
        LAB["P"]
        .Settlement(
            replace(b.a, stock=stock.copy(), hand=hand.copy(), mask=b.mask.copy())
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
    for actual, reference in zip(
        (b.stock, b.hand, b.sent - debit), expected, strict=True
    ):
        assert np.array_equal(actual, reference)
    end = {
        str(bank.names[int(i)]): int(b.stock[i]) for i in np.flatnonzero(b.stock[:-1])
    }
    return dict(
        setup=setup,
        cuts=cuts,
        residents=residents,
        sink=int(stock[-1]),
        end_sink=int(b.stock[-1]),
        books=bank.pages(before),
        end=end,
    )


def panel(width, priority, reverse, archive, clocks):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    names = {int(i): u for u, i in ids.items()}
    chart = {
        str(u): [
            [names.get(int(v)) for v in r[ids[u]]] for r in (base.near, base.priority)
        ]
        for u in ids
    }
    runs = {}
    for arm, kind, load in (
        ("flight", "flight", "B"),
        ("local", "local", "B"),
        ("blank", "flight", ""),
    ):
        b, cap = LAB["restored"](base, ids, kind, load)
        old = archive["singles"][arm]
        assert cap == old["capture"]
        lab = SOURCE["copy"](b)
        assert SOURCE["survey"](lab) == old["start"]
        for u in archive["fill"]:
            lab.funds(u, 1)
        assert (
            SOURCE["settle"](lab, reverse) == old["paid"]
            and SOURCE["survey"](lab) == old["final"]
        )
        for hold in (0, N) if arm == "flight" else (0,):
            for align in (0, 1):
                run = release(lab, hold, align, reverse)
                prior = clocks[f"{arm}/{N}/{hold}/{align}"]
                assert (
                    run["setup"] == prior["setup"]
                    and [run["cuts"].get(str(u), 0) for u in (N, K)] == prior["cuts"]
                )
                runs[f"{arm}/{hold}/{align}"] = run
    return dict(chart=chart, runs=runs)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    old = SOURCE["READ"]["load"](HERE.parents[1] / "books.json.gz")
    clocks = SOURCE["READ"]["load"](HERE.parent / "books.json.gz")
    data = {}
    for key in sorted(old):
        w, p, r = map(int, key.split("/"))
        data[key] = panel(w, p, r, old[key], clocks[key])
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "The full original collars reproduced every native continuation and quiescent endpoint."
    )


if __name__ == "__main__":
    main()
