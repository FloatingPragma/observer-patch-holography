"""Test an affine relation between two observers' specified receipt streams."""

from fractions import Fraction
from graphlib import TopologicalSorter
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE.parents[1] / "observer_clock/read.py"))
PILOT = HERE.parents[1] / "return_pilot"


def credits(pages, chart, home, payer):
    return [
        (home, i)
        for i, byte in enumerate(pages[home], 1)
        if byte % 8 >= 3
        and (payer is None or chart[str(home)]["incoming"][byte % 8 - 3] == payer)
    ]


def compare(parents, reference, peer, fit, check=None):
    lower, upper = FORK["project"](parents, reference)
    marks = [(n, event) for n, event in enumerate(peer, 1) if event in fit]
    lows = [(Fraction(0), 0, 0)]
    highs = []
    for k, (j, later) in enumerate(marks):
        for i, earlier in marks[:k]:
            if earlier in upper and later in lower:
                lows.append((Fraction(lower[later] - upper[earlier], j - i), i, j))
            if earlier in lower and later in upper:
                highs.append((Fraction(upper[later] - lower[earlier], j - i), i, j))
    lo = max(lows)
    hi = min(highs) if highs else None
    if check is not None:
        assert lo[0] < check and (hi is None or check < hi[0])
        lows_at_origin = [
            lower[event] - check * n for n, event in marks if event in lower
        ]
        highs_at_origin = [
            upper[event] - check * n for n, event in marks if event in upper
        ]
        if highs_at_origin:
            b = min(highs_at_origin)
            a = max(lows_at_origin, default=b - 2)
            assert a < b
            offset = (a + b) / 2
        else:
            offset = max(lows_at_origin, default=0) + 1
        fixed = {event: Fraction(k) for k, event in enumerate(reference, 1)}
        fixed.update({event: offset + check * n for n, event in marks})
        replay(parents, fixed)
    return lo, hi


def replay(parents, fixed):
    """Place every intervening payment strictly between its causal bounds."""
    order = list(TopologicalSorter(parents).static_order())
    grid = lcm(*(x.denominator for x in fixed.values()))
    step = Fraction(1, grid * (len(order) + 1))
    floor = min(fixed.values()) - 1
    dates = {}
    for node in order:
        t = max((dates[p] for p in parents[node]), default=floor) + step
        if node in fixed:
            assert t <= fixed[node]
            t = fixed[node]
        dates[node] = t


def record(chart, study, book, mode, epoch, check):
    o = study["drivers"][-1]
    (y,) = [h for h in chart[str(o)]["doors"] if h % 10**6 == 788051]
    k = study["clocks"][str(o)]
    parents, pages = FORK["history"](book, chart)
    reference = credits(pages, chart, o, k if mode == "pilot" else None)
    peer = credits(pages, chart, y, o if mode == "pilot" else None)
    opening = len(bytes.fromhex(book["prior"][str(y)]))
    fit = {event for event in peer if epoch == "whole" or event[1] > opening}
    return compare(parents, reference, peer, fit, check)


def verify():
    panels = FORK["READER"]["load"](PILOT / "meter.json.gz")
    assert panels.keys() == {"14", "18"}
    expected = {
        ("credits", "new", "0"): (Fraction(3, 4), Fraction(16, 29)),
        ("credits", "new", "1"): (Fraction(3, 5), Fraction(8, 15)),
        ("credits", "whole", "0"): (Fraction(3, 4), Fraction(16, 29)),
        ("credits", "whole", "1"): (Fraction(1), Fraction(8, 15)),
        ("pilot", "new", "0"): (Fraction(10, 9), Fraction(17, 15)),
        ("pilot", "new", "1"): (Fraction(1), Fraction(8, 7)),
        ("pilot", "whole", "0"): (Fraction(10, 9), Fraction(17, 15)),
        ("pilot", "whole", "1"): (Fraction(5, 4), Fraction(8, 7)),
    }
    for width, panel in panels.items():
        for key, endpoints in expected.items():
            mode, epoch, occ = key
            study = panel["trials"]["ring"][occ]
            observations = {}
            for variant in ("echo", "withheld"):
                for mark in (14, 15, 16, 17, 18, 22):
                    check = (
                        Fraction(9, 8)
                        if mode == "pilot" and endpoints[0] < endpoints[1]
                        else None
                    )
                    book = study["runs"][f"{variant}/{mark}"]
                    observations[variant, mark] = record(
                        panel["roster"], study, book, mode, epoch, check
                    )
            lo = max(x[0][0] for x in observations.values())
            hi = min(x[1][0] for x in observations.values() if x[1] is not None)
            assert (lo, hi) == endpoints
            if mode == "credits" and epoch == "new":
                decisive = observations["echo", 22 if occ == "0" else 18]
                assert (decisive[0][0], decisive[1][0]) == endpoints
                print(
                    width,
                    "occupied" if occ == "1" else "vacant",
                    "incompatible bounds and Y credit pairs:",
                    decisive,
                )
        print(
            width,
            "9/8 replays each powered pilot series; the occupied opening prefix excludes that transfer.",
        )


def long_series():
    panels = FORK["READER"]["load"](HERE.parent / "books.json.gz")
    late = FORK["READER"]["load"](HERE.parent / "late.json.gz")
    rates = {"233": Fraction(9, 8), "222": Fraction(3, 2)}
    limits = {
        ("ring", "233"): (Fraction(136, 121), Fraction(98, 87)),
        ("bypass", "233"): (Fraction(137, 122), Fraction(98, 87)),
        ("ring", "222"): (Fraction(142, 95), Fraction(140, 93)),
        ("bypass", "222"): (Fraction(130, 87), Fraction(140, 93)),
    }
    assert panels.keys() == late.keys() == {"14", "18"}
    for width, panel in panels.items():
        assert panel["roster"] == late[width]["roster"]
        for (guide, pattern), target in limits.items():
            lower, upper = [], []
            for occ, study in panel["trials"][guide].items():
                delayed = late[width]["trials"][guide][occ]
                assert all(
                    study[key] == delayed[key]
                    for key in ("clocks", "drivers", "members")
                )
                for control, bank in (
                    ("full", study),
                    ("stop86", study),
                    ("late86", delayed),
                ):
                    book = bank["runs"][f"{pattern}/{control}"]
                    lo, hi = record(
                        panel["roster"], study, book, "pilot", "new", rates[pattern]
                    )
                    lower.append(lo[0])
                    upper.append(hi[0])
                    raw_lo, raw_hi = record(
                        panel["roster"], study, book, "credits", "new", None
                    )
                    assert raw_lo[0] >= raw_hi[0]
            assert (max(lower), min(upper)) == target
            print(width, guide, pattern, "open slope interval", *target)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
    long_series()
