"""Test the interval limits with the pre-release journal at both ends."""

from pathlib import Path
from runpy import run_path
import sys

D = run_path(str(Path(__file__).with_name("peer_limits.py")))
L = D["L"]
A, C, P, W, Z, X, Y, R, diff = (L[k] for k in ("A", "C", "P", "W", "Z", "X", "Y", "R", "diff"))
FIRST = "bdddd1b54ee762f463553b5f6670a41f59b4bbe989d70b557c0dc348adb7d379"
FIX = "8cdfcfcf9728e7122213800a2e6b06658c18ab2829c025990b2c5a8ba3b221d1"


def prepare(row, h):
    # Every issue before the cut was funded by one grant. Every receipt
    # before the cut was parked. Thus the local word specifies both actions.
    grants = row["grants"] if "grants" in row else [row["purchase"]]
    return (row["paid"].get(str(h), ""), tuple((i, n) for u, i, n in grants if u == h))


def keep(row, key):
    return (*key, prepare(row, key[1]), prepare(row, key[3]))


def attach(row, span):
    return {keep(row, term): n for term, n in span.items()}


def panel(chart, row, start=None, after=()):
    L["issued"](chart, row)
    spans, edges = L["paths"](chart, row, start, after)
    return ([attach(row, t) for t in spans], [(a, b, keep(row, k), p) for a, b, k, p in edges])


def compare(chart, rows, correction):
    """Retain the preparation difference in the failed comparison."""
    assert set(correction) == {"long/ordered", "long/first"}
    forks, equations = [], []
    grants = [[33, 112, 1], [46, 179, 1]]
    for short in (True, False):
        name = "short" if short else "long"
        fork = rows[name+"/fork"]
        assert fork["grants"] == [[137, 49, 1], [221, 14, 1]] and not fork["prefix"]
        spans, circuit = panel(chart, fork, L["FORK"])
        forks.append(spans)
        equations.append(circuit)
        for group in ([rows] if short else [rows, correction]):
            ordered, first = (group[name+"/"+label] for label in ("ordered", "first"))
            L["issued"](chart, first)
            assert first["paid"] == ordered["paid"] and first["grants"] == grants
            assert first["prefix"] == {"33": "00", "52": "03"}
            assert C["entries"](chart, first["books"], 16)[:3] == (
                [29, -7, 7] if short else [7, -7, 29])
            expected = {"33": "00", "52": "030005", "79": "0302"} if short else {"46": "01", "31": "04"}
            assert ordered["prefix"] == expected
            assert ordered["grants"] == (grants if short else grants[::-1])
            measured, _ = panel(chart, ordered, after=[(Y, R)] if short else [(R, X)])
            assert measured[1:] == spans[1:3]
            if not short and group is rows:
                assert ordered["paid"]["79"] == "0105"
                assert measured[0] != forks[0][0]
                assert {k[:-2]: n for k, n in measured[0].items()} == {
                    k[:-2]: n for k, n in forks[0][0].items()}
            else:
                assert ordered["paid"]["79"] == "01" and measured[0] == forks[0][0]
    a, b = forks
    assert a[1] == b[1] and a[3:] == b[3:]
    assert A["Calibration"](*equations).implies(diff(diff(b[2], a[2]), diff(b[0], a[0])))
    return a[0], b[0]


def calibrate(chart, rows, *, other=(178, 19)):
    pairs, times, equations = {}, {}, []
    for s in range(5):
        for j in (range(9) if s < 2 else (int(s == 4), 8)):
            n = 1+j+s
            row = rows[f"{n}/{j}/{s}"]
            assert not row["prefix"]
            version = 23 + len(bytes.fromhex(row["paid"].get("176", "")))
            assert row["grants"] == [[176, version, 1], [*other, 1]]
            spans, circuit = panel(chart, row, L["START"])
            assert times.setdefault(n, spans[0]) == spans[0]
            equations.append(circuit)
            pairs[j, s] = spans
    for (j, s), paths in pairs.items():
        ref = pairs[j, 0]
        # With j fixed, only the return being measured and the route to R change.
        assert ref[1:4] == paths[1:4]
        assert diff(paths[4], ref[4]) == diff(pairs[8, s][4], pairs[8, 0][4])
    assert len(equations) == 24 and set(times) == set(range(1, 14))
    cal = A["Calibration"](*equations)
    unit = diff(times[2], times[1])
    for n, t in times.items():
        assert cal.implies(diff(diff(t, times[1]), unit, n-1))
    return times


def check():
    chart, *_ = Z["inputs"]()
    rows = P["new_cases"](chart, "memory", FIRST)
    correction = P["new_cases"](chart, "unturned", FIX)
    assert len(rows) == 31
    a, b = compare(chart, rows, correction)
    times = calibrate(chart, rows)
    assert a == times[1] and b == times[3]
    old = P["new_cases"](chart, "carrier", L["PINS"]["carrier"])["work"]
    now = rows["work"]
    assert now["books"] == old["books"] and now["cuts"] == old["cuts"]
    W["mount"](chart, now)
    _, route, _, inside = W["read"](chart, now["books"])
    W["prices"](chart, now, route)
    assert len(route) == 69 and route[-1] == 207
    assert attach(now, inside) == times[13]
    assert attach(old, inside) != times[13]
    assert "108" not in old["paid"] and now["paid"]["108"] == "04"

    # Even the stronger labels admit the two limiting assignments. Check
    # delays against the coarser labels, which forces every refinement.
    seen = {}
    for group in (rows, correction):
        for key, row in group.items():
            after = []
            if key.endswith("/ordered"):
                after = [(Y, R)] if key.startswith("short") else [(R, X)]
            elif key.endswith("/first"):
                after = [(X, R)]
            books = row["books"]
            edges = L["B"]["histories"](chart, books, set(map(int, books)), after=after)
            for sign, dates in D["dates"](chart, books, edges, after, seen):
                if key == "work":
                    assert D["minus"](dates[Y], dates[X]) == (210-8*sign, 26-2*sign)
    print("Both limits survive the full paid histories on the remounted flight.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
