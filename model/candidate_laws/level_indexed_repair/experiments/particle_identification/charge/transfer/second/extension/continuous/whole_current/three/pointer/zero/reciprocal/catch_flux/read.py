"""Calibrate a binary pickup from exterior receipts, then open held science records."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
cold = run_path(str(HERE.parent / "read.py"))
dipole = run_path(str(HERE.parents[1] / "dipole" / "program.py"))
chart = cold["chart"]
standards = ("W", "T", "LR", "TT")
components = ("B", "U", "D", "BB", "BBB", "UD", "UUD", "UDD")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def pockets(case):
    workers = set(case["sites"].values())
    return sorted({v for u in workers for v in chart(u)} - workers)


def menu(case):
    existing = {key: case["shots"][key]["recipe"] for key in (*standards, *components)}
    assert existing["B"] == "CCWMJKK" and existing["U"] == "CWWMJKK"
    # Keep B and its six common inputs fixed. Move its substituted C admission
    # to either remaining neighbour; this rotates the substitution only.
    return existing | {"at-L": "CLWMJKK", "at-R": "CRWMJKK"}


def outside(pages, exposure_count):
    # A pickup receives just the boundary pages and completed exposure count.
    return tuple(F(len(page), exposure_count) for page in pages)


def blind(shot, ordered):
    pages = [bytes.fromhex(shot["books"][str(p)]) for p in ordered]
    assert all(3 <= mark < 6 for page in pages for mark in page)
    return outside(pages, shot["repetitions"])


def bank(rows, which):
    return {key: sum(v[j] for j in which) for key, v in rows.items()}


def selectors(size):
    return [group for n in range(size + 1) for group in combinations(range(size), n)]


def enroll(standards_only, panels):
    options = []
    for s in panels:
        rates = bank(standards_only, s)
        if rates["W"] > rates["T"] and rates["LR"] == rates["TT"]:
            options.append(s)
    return options


def constraints(r):
    x, y = r["W"] - r["T"], r["LR"] - r["TT"]
    u, d = r["U"] - r["B"], r["D"] - r["B"]
    return x, y, u, d


def audit_flights(case, shot, opening, ordered, timed):
    # Unblind only to verify previously recorded per-exposure trajectories.
    cold["decode"](case, shot, opening)
    workers = set(case["sites"].values())
    logs = {int(u): iter(bytes.fromhex(s)) for u, s in shot["books"].items()}
    it = iter(bytes.fromhex(timed))
    for _ in range(shot["repetitions"]):
        for k in shot["recipe"]:
            u = case["sites"][k]
            while u in workers:
                door = next(logs[u])
                v = chart(u)[door]
                assert case["priority"][str(v)][next(logs[v]) - 3] == u
                u = v
            assert ordered[next(it)] == u
    assert next(it, None) is None and all(
        next(book, None) is None for book in logs.values()
    )


def exposures(ticks, size, selected):
    bits = [int(i in selected) for i in bytes.fromhex(ticks)]
    assert len(bits) % size == 0
    return [sum(bits[j : j + size]) for j in range(0, len(bits), size)]


def resolution(streams, reduce, limit):
    """Test all possible initial exposures on each enrolled cycle."""
    for n in range(1, limit + 1):
        readings = {}
        for name, series in streams.items():
            assert n <= len(series)
            doubled = series + series
            readings[name] = {reduce(doubled[i : i + n]) for i in range(len(series))}
        if all(readings[x].isdisjoint(readings[y]) for x, y in ("BU", "BD", "UD")):
            return n, readings
    raise AssertionError("No distinguishing window")


def identify(arrivals, panel):
    exact = {}
    for k in "BUD":
        tape = bytes.fromhex(arrivals[k])
        exact[k] = [tape[j : j + 7] for j in range(0, len(tape), 7)]
    channels = {
        k: [tuple(i in panel for i in row) for row in s] for k, s in exact.items()
    }
    counts = {k: [sum(row) for row in s] for k, s in channels.items()}
    assert exact["B"][0] == exact["U"][0] == bytes([2, 7, 4, 2, 0, 3, 5])
    common = set.intersection(*(set(series) for series in channels.values()))
    assert len(common) == 37
    for series, expected in ((exact, 3), (channels, 5), (counts, 13)):
        assert resolution(series, tuple, expected)[0] == expected
    n, totals = resolution(counts, sum, 28)
    assert n == 28 and totals == {
        "B": {116, 117},
        "U": {119, 120, 121, 122},
        "D": {113, 114, 115},
    }
    print(
        "28 purchases, every exposure phase:", {k: sorted(v) for k, v in totals.items()}
    )


def sealed(case, data):
    pocket = pockets(case)
    panels = selectors(len(pocket))
    assert len(panels) == 256
    shots = case["shots"] | data["additional"]
    field = {k: blind(shots[k], pocket) for k in standards}
    (panel,) = enroll(field, panels)
    names = {pocket[j] for j in panel}
    assert names == {32674323, 32674377, 32674404, 32674430}
    opening = cold["decode"](
        case,
        case["setup"],
        {int(u): v for u, v in case["doors"].items()},
        commissioning=True,
    )
    funds = menu(case)
    rates = bank({k: blind(shots[k], pocket) for k in funds}, panel)
    assert constraints(rates) == (F(3, 13), 0, F(2, 13), F(-1, 13))
    assert cold["component_differences"](rates) == [F(n, 13) for n in (2, -1, 1, 3, 0)]
    rotated = [rates[k] - rates["B"] for k in ("U", "at-L", "at-R")]
    assert rotated == [F(n, 13) for n in (2, 2, -4)]
    arms = {}
    for name, recipe in funds.items():
        shot = shots[name]
        assert shot["recipe"] == recipe
        assert sum(blind(shot, pocket)) == len(recipe)
        ticks = data["arrivals"][name]
        audit_flights(case, shot, opening, pocket, ticks)
        counts = exposures(ticks, len(recipe), panel)
        complement = exposures(ticks, len(recipe), set(range(8)) - set(panel))
        assert all(
            a + b == len(recipe) for a, b in zip(counts, complement, strict=True)
        )
        assert F(sum(counts), len(counts)) == rates[name]
        arms[name] = counts
    print("Pickup", sorted(names), "per seven", [str(rates[k]) for k in "BUD"])
    for k in "BUD":
        print(
            k,
            sorted(Counter(arms[k]).items()),
            "outside the bank",
            sorted({7 - a for a in arms[k]}),
        )
    assert [Counter(arms[k]) for k in "BUD"] == [
        {3: 32, 4: 158, 5: 68, 6: 2},
        {3: 14, 4: 117, 5: 76, 6: 1},
        {3: 30, 4: 132, 5: 46},
    ]
    identify(data["arrivals"], panel)
    return names, arms


def unheld_outside(earlier, selected, core, reverse):
    # One site's own receipts/issue words resolve which side of its contact paid.
    readings = []
    for u in selected:
        incoming = cold["prior"]["r"]["past"]["incoming"](u, reverse)
        page = bytes.fromhex(earlier.get(str(u), ""))
        outward = sum(i >= 3 and incoming[i - 3] in core for i in page)
        back = sum(i < 3 and chart(u)[i] in core for i in page)
        stock_gain = sum(1 if i >= 3 else -1 for i in page)
        readings.append((outward, outward - back, stock_gain))
    return readings


def free(case, selected):
    rows = load(HERE.parents[1] / "dipole" / "books.json.gz")
    sites = set(case["sites"].values())
    pocket = pockets(case)
    positives = {}
    for opening, shots in rows.items():
        for orientation in range(3):
            for role in {0, orientation}:
                core = {dipole["rotate"](u, role) for u in sites}
                outer = [dipole["rotate"](u, role) for u in pocket]
                field = {}
                for k, old in (
                    ("W", "W"),
                    ("T", "T"),
                    ("LR", "side"),
                    ("TT", "2T"),
                    ("B", "B"),
                    ("U", "U"),
                    ("D", "D"),
                ):
                    earlier = shots[f"{old}/{orientation}"][0]
                    field[k] = unheld_outside(
                        earlier, outer, core, opening == "opposite"
                    )
                for i in range(3):
                    vals = {k: [v[i] for v in row] for k, row in field.items()}
                    panels = enroll(
                        {k: vals[k] for k in standards}, selectors(len(outer))
                    )
                    for panel in panels:
                        x, _, u, d = constraints(bank(vals, panel))
                        assert (3 * u, 3 * d) != (2 * x, -x)
                    frozen = tuple(j for j, u in enumerate(pocket) if u in selected)
                    results = constraints(bank(vals, frozen))
                    key = orientation, role, i
                    value = len(panels), results
                    assert value == positives.setdefault(key, value)
    assert positives[0, 0, 0] == (0, (2, -4, 0, -1))
    assert positives[0, 0, 1] == (32, (1, -1, 0, -1))
    assert positives[0, 0, 2] == (64, (0, 0, 0, 0))
    print(
        "Free sorted by source turn and pickup turn. Entries: calibrated subset count, then (W-T, side, U-B, D-B) on frozen selection."
    )
    for orientation, role, i in sorted(positives):
        if i == 0:
            print(orientation, role, positives[orientation, role, i])


def main():
    original = load(HERE.parent / "books.json.gz")
    data = load(HERE / "flights.json.gz")
    assert set(data) == {"eight", "opposite"}
    first, a = sealed(original["eight"], data["eight"])
    second, b = sealed(original["opposite"], data["opposite"])
    assert first == second and a == b
    free(original["eight"], first)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
