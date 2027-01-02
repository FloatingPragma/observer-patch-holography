"""Check the two local gap comparisons and the limits of fixed turn prices."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE / "radar.py"))
A, B, CONTROL = (RADAR[key] for key in ("A", "B", "CONTROL"))

# Unit flights and turns, with the following exceptions. Each table is a
# separate control on issue-to-next-receipt intervals within a single grant.
TWO_LAUNCHERS = {(35, 18, 35): 13, (52, 33, 16): 13, (33, 54, 33): 25, (56, 83, 114): 9}
B_ONLY = {(52, 33, 52): 13, (52, 79, 110): 49, (56, 83, 114): 9}


def bill(path):
    """Count each directed flight and each turn between consecutive flights."""
    return Counter(pairwise(path)) + Counter(zip(path, path[1:], path[2:]))


def intervals(prefix, roster, books, path):
    """Index every return within this grant by reader and final receipt number."""
    suffix = defaultdict(bytearray)
    issued = {}
    result = {}
    for i, (u, v) in enumerate(pairwise(path)):
        issued[u] = i
        suffix[u].append(roster[u][0].index(v))
        suffix[v].append(3 + roster[v][1].index(u))
        if v in issued:
            word = bytes.fromhex(prefix.get(str(v), "")) + bytes(suffix[v])
            credit = sum(op >= 3 for op in word)
            result[v, credit] = word, bill(path[issued[v] : i + 2])
    assert {str(u): w.hex() for u, w in suffix.items()} == books
    return result


def gap(panel, launches, reader, credit, version, tail):
    # The preceding receipt, issue and return agree in both books. The
    # initial handling turn thus cancels in the receipt-to-receipt difference.
    (left, long), (right, short) = (panel[h][reader, credit] for h in launches)
    assert left == right and len(left) == version and left[-3:] == bytes(tail)
    return long, short


def counts(cost):
    return tuple(sum(n for k, n in cost.items() if len(k) == size) for size in (2, 3))


def uncertainty(x1, x2, y1, y2, rx, ry, extra):
    """Coefficients of 1 and k for a family with unit flights and k >= 0."""
    xstart, ystart = (7, 16, 7), (56, 83, 56)
    prices = {(52, 33, 16): 13, (33, 16, 29): 21, (110, 147, 110): 53}
    slope = {(83, 56, 37), (110, 147, 110)}

    def pair(b):
        return (
            sum(n * prices.get(t, 1) for t, n in b.items()),
            sum(b[t] for t in slope),
        )

    for interval in (x1, x2):
        assert pair(interval + Counter([xstart])) == pair(rx) == (24, 0)
    assert pair(y1 + Counter([ystart])) == (104, 1)
    assert pair(y2 + Counter([ystart])) == pair(ry) == (60, 1)
    assert pair(extra) == (44, 0)


def check_gaps(panels):
    # X at 16, credits 82 to 83. Y at 83, credits 13 to 14.
    y = {k: gap(p, (33, 52), 83, 14, 27, (3, 0, 3)) for k, p in panels.items()}
    assert y[A] == y[CONTROL]
    ya, yb = y[A], y[B]
    assert [counts(c)[0] for c in (*ya, *yb)] == [36, 30, 30, 24]
    assert ya[0] + yb[1] == ya[1] + yb[0]
    # In B, receipt 82 of 16 occurred before the launch.
    assert all((16, 83) not in panels[B][h] for h in (81, 33))

    loop1 = bill([33, 52, 79, 108, 81, 54, 33])
    loop2 = bill([33, 16, 29, 16, 33, 54, 33])
    first = loop1 + Counter([(54, 33, 16)])
    second = loop2 + Counter([(54, 33, 52)])
    extra = first + second
    assert counts(extra) == (12, 12)
    for label in (A, CONTROL):
        x1, x2 = gap(panels[label], (81, 33), 16, 83, 165, (3, 2, 5))
        y1, y2 = y[label]
        assert [counts(c)[0] for c in (x1, x2)] == [12, 6]
        # Compare coefficients by addition. Counter subtraction drops deficits.
        toward16, toward52 = Counter([(52, 33, 16)]), Counter([(52, 33, 52)])
        assert x1 + toward16 == x2 + toward52 + first
        assert y1 + toward52 == y2 + toward16 + second
        assert x1 + y1 == x2 + y2 + extra

        # The following interval on each clock is a repeatable reference.
        # Include the initial turn after the incoming ticket in each denominator.
        rx = bill([16, 29, 16]) + Counter([(33, 16, 29)])
        ry = bill([83, 110, 147, 110, 83]) + Counter([(56, 83, 110)])
        for h in (81, 33):
            assert panels[label][h][16, 84][1] + Counter([(33, 16, 29)]) == rx
        for h in (33, 52):
            assert panels[label][h][83, 15][1] + Counter([(56, 83, 110)]) == ry
        assert rx <= extra and counts(extra - rx) == (10, 10)
        assert (extra - rx) + rx == extra
        uncertainty(x1, x2, y1, y2, rx, ry, extra)
        # The sum is at least 12(f_min + w_min), so one difference is at
        # least 6(f_min + w_min). Constant prices attain both bounds.
        for long, short in ((x1, x2), (y1, y2)):
            flights, turns = counts(short)
            assert counts(long) == (flights + 6, turns + 6)
    print("In A and its control the two differences sum to 12 flights and 12 turns.")


def check_table(runs, prices, total, classes):
    """Compare all intervals ending at identical ordinary signed prefixes."""
    durations = defaultdict(list)
    n = 0
    for run in runs:
        for (reader, _), (word, cost) in run.items():
            durations[reader, word].append(
                sum(q * prices.get(k, 1) for k, q in cost.items())
            )
            n += 1
    assert n == total and Counter(map(len, durations.values())) == classes
    assert all(len(set(values)) == 1 for values in durations.values())


def receipt_word(word, credit):
    stop = [j for j, op in enumerate(word, 1) if op >= 3][credit - 1]
    return word[:stop]


def partners(prefix, roster, sink, cases, records, label):
    """Match both ends, including all reciprocal reports through the cited receipts."""
    books = {}
    for u, case in cases.items():
        books[u] = RADAR["C"]["joined"](prefix, [case["books"]])
        derived = RADAR["reports"](books[u], roster, sink, {7, 16, 18, 33, 83})
        for k, values in records[str(u)].items():
            assert derived[k] == values
    if label == B:
        return
    for readers, launches, end, dates, rival in (
        ((16, 7), (81, 33), 84, [95, 96, 96], 33),
        ((83, 18), (33, 52), 15, [53, 56, 56], 16),
    ):
        a, b = readers
        matched, control = [], []
        for u in launches:
            marks = records[str(u)]
            dates_a = marks[f"{a}/{b}"][:end]
            assert dates_a[-3:] == dates
            last = dates[-1]
            matched.append(
                (
                    receipt_word(books[u][a], end),
                    dates_a,
                    receipt_word(books[u][b], last),
                    marks[f"{b}/{a}"][:last],
                )
            )
            control.append(marks[f"{a}/{rival}"][end - 3 : end - 1])
        assert matched[0] == matched[1]
        events = [roster[a][op >= 3][op % 3] for op in matched[0][0][-5:]]
        assert events == ([7, 7, 33, 29, 29] if a == 16 else [56, 56, 56, 110, 110])
        assert control == ([[50, 52], [50, 51]] if a == 16 else [[81, 84], [79, 82]])
        print(label, a, "sees", b, dates, "but sees", rival, control)


# Unit flights and unit handling apart from six turns and one local bit.
WITH_MEMORY = {
    (35, 18, 35): 13,
    (52, 33, 16): 13,
    (52, 79, 110): 25,
    (56, 83, 114): 129,
    (16, 29, 16): 21,
    (56, 83, 110): 121,
    ("two issues at 52",): 44,
}


def marked_interval(prefix, roster, case, path):
    """Add only the marked interior turn to each issue-to-receipt bill."""
    (pos,) = [i for i in range(1, len(path) - 1) if path[i - 1 : i + 2] == [35, 52, 33]]
    word = RADAR["C"]["joined"](prefix, [case["books"]])[52]
    initial = sum(op >= 3 for op in bytes.fromhex(prefix["52"]))
    credit = initial + path[1 : pos + 1].count(52)
    earlier, recent, received = receipt_word(word, credit)[-3:]
    assert received >= 3 and roster[52][1][received - 3] == 35 and recent < 3
    marked = earlier < 3
    assert marked == (path[0] == 52)
    assert credit == (35 if marked else 36)

    prior = {}
    result = intervals(prefix, roster, case["books"], path)
    for end, (a, b) in enumerate(pairwise(path), 1):
        prior[a] = end - 1
        if marked and b in prior and prior[b] < pos < end:
            start = sum(op >= 3 for op in bytes.fromhex(prefix[str(b)]))
            index = start + path[1 : end + 1].count(b)
            result[b, index][1]["two issues at 52",] += 1
    return result


def memory_check(records):
    check_table(
        (run for group in records.values() for run in group.values()),
        WITH_MEMORY,
        298,
        {3: 33, 4: 1, 6: 10, 9: 15},
    )
    for label in (A, CONTROL):
        for launches, reader, credit, first, second, target in (
            ((81, 33), 16, 83, (7, 16, 7), (33, 16, 29), 24),
            ((33, 52), 83, 14, (56, 83, 56), (56, 83, 110), 128),
        ):
            for u in launches:
                for endpoint, turn in ((credit, first), (credit + 1, second)):
                    _, cost = records[label][u][reader, endpoint]
                    assert (
                        WITH_MEMORY.get(turn, 1)
                        + sum(n * WITH_MEMORY.get(t, 1) for t, n in cost.items())
                        == target
                    )
    print(
        "With one bit at 52 all 298 intervals match by signed prefix and both ratios equal one."
    )


def main():
    records = RADAR["Z"]["load"](
        "partners.json.gz",
        "48b231877748523f0e40c263ef82a3e8fe0a3e4fc985e388bc5f3018bb495b70",
    )
    panels, extended = {}, {}
    for label, prefix, roster, sink, cases, paths in RADAR["load"]():
        assert sum(op >= 3 for op in bytes.fromhex(prefix["16"])) == (
            82 if label == B else 81
        )
        assert sum(op >= 3 for op in bytes.fromhex(prefix["83"])) == 12
        partners(prefix, roster, sink, cases, records[label], label)
        extended[label] = {
            u: marked_interval(prefix, roster, case, paths[u])
            for u, case in cases.items()
        }
        panels[label] = {
            h: intervals(prefix, roster, case["books"], paths[h])
            for h, case in cases.items()
        }
    check_gaps(panels)
    memory_check(extended)
    runs = (panels[k][h] for k in (A, B) for h in (81, 33))
    check_table(runs, TWO_LAUNCHERS, 144, {2: 40, 4: 16})
    check_table(panels[B].values(), B_ONLY, 92, {1: 33, 2: 7, 3: 15})
    print("Two launchers fit all 144 intervals. B alone fits all 92 intervals.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
