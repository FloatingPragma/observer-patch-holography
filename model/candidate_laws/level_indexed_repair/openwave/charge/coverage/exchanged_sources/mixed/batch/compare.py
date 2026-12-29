"""Compare a three-unit interior admission to three simultaneous neighbour grants."""

import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
EXCHANGE = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
LAB = EXCHANGE["LAB"]
COMMON = EXCHANGE["DESIGN"]["COMMON"]
OUTLETS = tuple(range(32, 38))


def funded(parent, sites, serial=False):
    bank = LAB["reserve"](parent, sites)
    if serial:
        EXCHANGE["run"](bank, sites)
    else:
        LAB["advance_reserved"](bank, sites)
    assert bank.settled and not bank.remaining
    return bank


def additions(parent, bank):
    return [
        bank.words(u)[len(parent.words(u)):].tobytes().hex()
        for u in range(LAB["N"])
    ]


def compare(left, right):
    # Native journal() adds addresses, tickets, clocks, original-page
    # creation and local funding annotations to the compact historical words.
    same = [
        u for u in OUTLETS
        if list(left.journal(u)) == list(right.journal(u))
    ]
    pages = [u for u in OUTLETS if np.array_equal(left.page[u], right.page[u])]
    marks = {
        u: [left.known[u].tolist(), right.known[u].tolist()]
        for u in OUTLETS if not np.array_equal(left.known[u], right.known[u])
    }
    return dict(journal=same, page=pages, differingDeliveredMarks=marks)


def acquire():
    cold = LAB["native_open"](5007, False)
    calibration = LAB["read"]("calibration.json.gz")["openings"]
    start = next(r for r in calibration if (r["seed"], r["reverse"]) == (5007, False))
    assert [cold.words(u).tobytes().hex() for u in range(38)] == start["books"]
    assert cold.a.bea == 11
    assert {u for u in range(38) if cold.a.sink in cold.near[u]} == set(OUTLETS)
    results = {}
    for name, opening in (("cold", cold), ("common", funded(cold, COMMON, serial=True))):
        assert np.all(opening.stock[:38] == 1) and np.all(opening.mask[:38] == 31)
        trials = {}
        for site in range(32):
            neighbours = opening.near[site].tolist()
            local, spread = [site] * 3, neighbours
            left, right = funded(opening, local), funded(opening, spread)
            measurement = compare(left, right)
            assert measurement["page"] == list(OUTLETS)
            assert (measurement["journal"] == list(OUTLETS)) == (site < 20)
            trial = dict(neighbours=neighbours, batch=measurement)
            # Store raw local work from the common prefix on both arms.
            trial["outletBooks"] = [
                [books[u] for u in OUTLETS]
                for books in (additions(opening, left), additions(opening, right))
            ]
            if site < 20:
                assert not set(OUTLETS).intersection(neighbours)
                for field in ("stock", "hand", "mask"):
                    assert np.array_equal(getattr(left, field), getattr(right, field))
                assert left.progress[0] % 2 == right.progress[0] % 2
                a = funded(opening, local, serial=True)
                b = funded(opening, spread, serial=True)
                trial["serial"] = compare(a, b)
                trial["serialOutletBooks"] = [
                    [books[u] for u in OUTLETS]
                    for books in (additions(opening, a), additions(opening, b))
                ]
                trial["challenges"] = {}
                for donor in (0, 37):
                    x, y = funded(left, [donor]), funded(right, [donor])
                    extra = additions(left, x)
                    assert extra == additions(right, y)
                    seen = compare(x, y)
                    assert seen["journal"] == list(OUTLETS) and seen["page"] == list(OUTLETS)
                    trial["challenges"][donor] = dict(allNewWords=extra, comparison=seen)
            else:
                assert set(OUTLETS).intersection(neighbours)
            trials[site] = trial
        results[name] = trials
        exceptional = [u for u in range(20) if trials[u]["batch"]["differingDeliveredMarks"]]
        assert exceptional == [0, 3, 5, 11, 14, 18]
        serial = [u for u in range(20) if trials[u]["serial"]["journal"] == list(OUTLETS)]
        expected = ([u for u in range(20) if u not in (1, 5, 12)] if name == "cold"
                    else [0, 1, 2, 3, 6, 7, 12, 13, 18, 19])
        assert serial == expected
    return results


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    packed = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(packed, mtime=0))
    assert gzip.decompress(target.read_bytes()) == packed
    print("Both openings: 20 interior batch pairs, 12 boundary controls, two held challenges.")
