"""Discharge the retained target, then read two complete funded interrogation turns."""

import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "acquire.py"))
PI, LAB, SPHERE, post, price = (
    OLD[k] for k in ("PI", "lab", "sphere", "post", "price")
)
T, A, B, RECEIVER, Z, D, W, M = (
    OLD[k] for k in ("T", "A", "B", "RECEIVER", "Z", "D", "W", "M")
)


def allow(bank, ids, site, count):
    return [int(LAB["mounted"](bank, [ids[site]])) for _ in range(count)]


def dated(bank, run):
    start = LAB["counts"](bank)
    run()
    return LAB["delta"](bank, start)


def survey(bank, ids):
    out = []
    for extra in range(3):
        # Admission to M independently purchases two three-door turns.
        cp = post(bank, ids, [RECEIVER] * extra + [Z] * (2 - extra) + [M] * 8)

        def measure():
            assert allow(cp, ids, M, 3) == [0] * 3
            status = allow(cp, ids, RECEIVER, 32)
            assert status[-1] == 8 and status == sorted(status)
            assert allow(cp, ids, M, 3) == [0] * 3

        out.append(dated(cp, measure))
    return out


def cut(bank, ids, reporters):
    return dict(
        doors=LAB["inventory"](bank, ids, reporters),
        price=price(bank, ids, [T])[str(T)],
    )


def exposure(aligned, ids, reporters, offset, refilled):
    cp = post(aligned, ids, [T] * offset + [Z] * (6 - offset))
    initial = cut(cp, ids, reporters)

    def spend():
        status = allow(cp, ids, T, 16)
        assert status[-1] == 8 and status == sorted(status)

    spent = dated(cp, spend)
    price_cuts = [cut(cp, ids, reporters)]
    surveys = [survey(cp, ids)]
    slots = []
    for i in range(6):
        cp = post(cp, ids, [D] * 4 + [A if refilled else Z] * 3)

        def slot():
            assert allow(cp, ids, D, 3) == [0] * 3
            if refilled:
                assert allow(cp, ids, A, 3) == [0] * 3
            assert allow(cp, ids, T, 1) == ([0] if refilled else [8])

        slots.append(dated(cp, slot))
        surveys.append(survey(cp, ids))
        if i in (2, 5):
            price_cuts.append(cut(cp, ids, reporters))
    cp = post(cp, ids, [D] * 4)
    close = dated(cp, lambda: allow(cp, ids, D, 3))
    return dict(
        initial=initial,
        spent=spent,
        cuts=price_cuts,
        surveys=surveys,
        slots=slots,
        closing=close,
    )


def acquire(width):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz", "rt") as stream:
        reporters = json.load(stream)["reporters"]
    with gzip.open(HERE.parent / "books.json.gz", "rt") as stream:
        archive = json.load(stream)
    by_priority = []
    for priority in range(2):
        bare, ids, roster = LAB["apparatus"](width, priority, False, reporters)
        cases = {}
        for mode, x in product(("live", "direct"), (-1, 0, 1)):
            bank, prefix = OLD["prepare"](bare, ids, reporters, mode, x)
            assert prefix == archive[f"{priority}/{mode}/{x}"]["start"]
            aligned = post(bank, ids, [A] * 3)
            turn = [OLD["attempt"](aligned, ids, A) for _ in range(3)]
            if mode == "live":
                assert turn == archive[f"{priority}/{mode}/{x}"]["aligned"]["turn"]
            for offset in (0, 3, 6):
                cases[f"{mode}/{x}/{offset}"] = exposure(
                    aligned, ids, reporters, offset, True
                )
            if mode == "live" and x == 0:
                cases["no-refill"] = exposure(aligned, ids, reporters, 3, False)
        by_priority.append(dict(roster=roster, cases=cases))
    return by_priority


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = acquire(5)
    assert records == acquire(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "38 native histories, 798 disposable readout copies, identical at both collars."
    )
