"""Match two traversals from named receipts, retaining the manual transfer at V."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path


LAB = run_path(str(Path(__file__).with_name("turn_pair.py")))
ROUTE = "UCXHVYDCU"
NAMES = "UCXHVYDPSO"
LOW = (2034, 2039, 2036, 1995, 1998, 1993, 2032, 2045, 1941, 1997)
HIGH = (65180, 65183, 65176, 65165, 65166, 65163, 65178, 65157, 65171, 65161)


def occurrence(word, code, ordinal):
    j = -1
    for _ in range(ordinal):
        j = word.index(code, j + 1)
    return j


def intake(word, j):
    """Maximal adjacent receipts containing j. No simultaneity inferred here."""
    assert word[j] >= 3
    lo, hi = j, j + 1
    while lo and word[lo - 1] >= 3:
        lo -= 1
    while hi < len(word) and word[hi] >= 3:
        hi += 1
    return lo, hi


def trace(chart, ids, books, m, manual):
    """Follow a named outgoing payment in the first block of issues."""
    u, v = ids["U"], ids["V"]
    names = {value: name for name, value in ids.items()}
    start = 3 + chart[u][1].index(ids["P"])
    j = occurrence(books[u], start, m)
    ordinals, tickets = [], {}
    for a, b in pairwise(ROUTE):
        x, y = ids[a], ids[b]
        page = books[x]
        lo, hi = intake(page, j)
        if x == v:
            assert j == hi - 1
            at_v = "".join(names[chart[x][1][q - 3]] for q in page[lo:hi])
        stop = hi
        while stop < len(page) and page[stop] < 3:
            stop += 1
        out = chart[x][0].index(y)
        assert page.count(out, hi, stop) == 1
        issue = page.index(out, hi, stop)
        ordinal = page.count(out, 0, issue + 1)
        ordinals.append(ordinal)
        inc = 3 + chart[y][1].index(x)
        j = occurrence(books[y], inc, ordinal)
        debit = sum(q < 3 for q in page[: issue + 1])
        credit = sum(q >= 3 for q in books[y][: j + 1])
        tickets[a + b] = [x, y, out, inc, debit, credit]
    assert ordinals == [m + d for d in (0, 0, 0, 0, 2, 1, 2, 2)]
    lo, hi = intake(books[u], j)
    at_u = "".join(names[chart[u][1][q - 3]] for q in books[u][lo:hi])
    issued = [tickets["XH"], tickets["HV"]]
    if issued == manual:
        assert at_v in ("YOH", "OYH") and at_u in ("CS", "SC")
        clock, end = "S", m + 1
    else:
        assert all(a != b for a, b in zip(issued, manual, strict=True))
        assert at_v == "H" and at_u in ("CP", "PC")
        clock, end = "P", m + 2
    mark = occurrence(books[u], 3 + chart[u][1].index(ids[clock]), end)
    assert lo <= mark < hi
    return ordinals, at_v, at_u, clock, end


def summary():
    panels = LAB["summary"]()
    originals = LAB["archive"](2) | LAB["archive"](3)
    results = {}
    for level, rev in LAB["PANELS"]:
        for flip in (False, True):
            panel = panels[level, rev, flip]
            chart, at = LAB["P"]["layout"](level, flip)
            ids = dict(zip(NAMES, (at[u] for u in LOW), strict=True))
            assert tuple(ids.values()) == (HIGH if level == 202 else LOW)
            for n in range(1, 5):
                key = level, rev, flip, str(n)
                trial = panel[str(n)]
                assert trial["launches"] == (n,)
                (pulse,), _, raw = originals[key]
                trigger, _, manual = pulse
                assert trigger == n and manual[0][-1] == 3 * n
                books = trial["books"]
                assert all(books[u].hex() == raw[str(u)] for u in ids.values())
                two = tuple(trace(chart, ids, books, m, manual) for m in (n, n + 1))
                assert two[0][3:] == ("S", n + 1)
                assert two[1][3:] == ("P", n + 3)
                if flip:
                    old = results[level, rev, False, str(n)]
                    for (a, v, u, *end), (b, w, z, *past) in zip(two, old, strict=True):
                        assert a == b and end == past and u == z[::-1]
                        assert v[-1] == w[-1] == "H" and v[:-1] == w[:-1][::-1]
                results[key] = two
    assert len(results) == 24
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = summary()
    print("24 single launches, 48 traversals. Initial and subsequent arrivals at V")
    print(Counter((a[1], b[1]) for a, b in rows.values()))
