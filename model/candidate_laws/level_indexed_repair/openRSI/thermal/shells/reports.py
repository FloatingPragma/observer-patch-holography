"""How many reports survive a nonzero delay width? See REPORTS.md."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trit.py"))
W = T["W"]
PATTERNS = {pair: row[-1] for pair, row in W["CASES"].items()}


def gap(a):
    return max(a) - min(a)


def assignments(word, n, cap):
    """All times in h units. Extend one step beyond the last actual block."""
    a = {1: Q(0)}
    b = {1: Q(0)}
    spacing = Q(2)
    for index, j in enumerate(range(1, n + 1, 3)):
        late = int(word[(index - 1) % 4]) if index else 0
        if cap == 2:
            step, start, spacing = 9, 4, Q(1)
        elif cap == 1 and word in ("1010", "0000"):
            alt = index % 2
            step = 8 - alt
            if word == "1010":
                start, spacing = 4 - 2 * alt, Q(1)
            else:
                start, spacing = 4 - Q(alt, 2), Q(5, 2)
        else:
            step, start = 24 - 4 * late, 12 - 4 * late
        for z in (1, 2, 3):
            b[j + z] = b[j] + Q(z * step, 3)
        a[j + 1] = b[j] + start
        a[j + 2] = a[j + 1] + 2 * spacing
        # The other receipt is free between selected triples.
        a[j + 3] = a[j + 2] + 1
    for values in (a, b):
        assert all(values[i + 1] > values[i] for i in range(1, n))
    return a, b, spacing


def verify(word, books, raw, arcs, cap):
    n = len(raw[1])
    a, b, s = assignments(word, n, cap)
    spreads = []
    for dest, src, series, origin in ((a, b, raw[0], 122), (b, a, raw[1], 121)):
        times = []
        for i, k in enumerate(series, 1):
            if k <= origin:
                continue
            assert dest[i] > src[k - origin]
            if i == 1 or k != series[i - 2]:
                times.append(dest[i] - src[k - origin])
        spreads.append(gap(times))
    assert sum(spreads) <= cap
    dates = {(19, 2 * i - 1): a[i] for i in range(1, n + 1)}
    dates.update({(40, 2 * i - 1): b[i] for i in range(1, n + 1)})
    samples = {}
    for j in range(1, n, 3):
        stop = 2 * j + 1
        assert books[19][stop - 2 : stop + 2] == [0, 8, -8, 8]
        dates[19, stop + 1] = a[j + 1] + s
        for pos in range(3):
            when = dates[19, stop + pos]
            assert when == a[j + 1] + pos * s
            tick = (when - a[2]) / s
            assert tick.denominator == 1
            # The two small clocks repeat every third step. The long one
            # uses distinct steps up to its final sample.
            label = tick if s == 2 else tick % 3
            assert samples.setdefault(label, pos) == pos
    levels = len(samples) if s != 2 else 1 + max(samples)
    assert levels >= 3 and (levels - 1) / (levels * s) <= Q(2, 3)
    # Check every dated causal comparison in all eight matched books.
    latest = {}
    for event in TopologicalSorter(arcs).static_order():
        prior = max((latest[v] for v in arcs[event]), default=-1)
        if event in dates:
            assert dates[event] > prior
        latest[event] = dates.get(event, prior)
    return tuple(b[i] for i in range(1, n + 1))


def compare(rows, rev):
    readers = {}
    seen = set()
    for (u, n, v, m), words, raw in rows:
        assert m == n and n % 20 == 0 and n >= 60
        word = PATTERNS[u, v]
        assert word not in readers
        seen.add((words[-1], tuple(raw[1])))
        books = T["P"]["decode"](words, rev)
        arcs = T["predecessors"](books)
        assert len(raw[0]) == len(raw[1]) == 3 * n // 10
        for t, j in enumerate(range(4, 14, 3)):
            assert raw[0][j - 1] < 122 + j
            assert raw[0][j] == 122 + j - 3 * int(word[t])
            assert raw[0][j + 1] == 122 + j
            assert raw[1][j + 1] < 121 + j + 1 == raw[1][j + 2]
        readers[word] = [verify(word, books, raw, arcs, cap) for cap in range(3)]
    assert len(readers) == 4 and len(seen) == 1
    for cap, size in enumerate((4, 3, 1)):
        assert len({dates[cap] for dates in readers.values()}) == size
    assert readers["0000"][1] == readers["1010"][1]


def check():
    for x, y in combinations(set(PATTERNS.values()) - {"0000"}, 2):
        diffs = {int(i) - int(j) for i, j in zip(x, y, strict=True)}
        assert {-1, 1} <= diffs
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    panels = 0
    for config, _, *rows in data:
        for n in (60, 80):
            compare([row for row in rows if row[0][1] == row[0][3] == n], config[0])
            panels += 1
    for name, digest in run_path(str(HERE / "both.py"))["PANELS"].values():
        for config, *rows in W["R"]["read"](HERE / (name + ".json.gz"), digest):
            compare([(menu, *result) for menu, _, result in rows[:4]], config[0])
            panels += 1
    assert panels == 8
    print(
        "Both priorities on 60, 80, 1820 and 3120. Counts at widths 0, h and 2h are 4, 3 and 1."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
