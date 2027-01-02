"""Cross-check four causal chains on the separate six-purchase archive."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CROSS = HERE.parents[4] / "openwave/clock_crossing"
DIGEST = "c2c2caf7c989869e520a44dc8f85ad4f2630e17f2c020f5f487071232a55e102"

# One-based ranges, selected after the experiment. Orders are checked below.
CHAINS = {
    (2, "A"): {
        19: [(40, 4, 20), (19, 10, 52), (40, 41, 83), (19, 73, 93)],
        40: [(40, 1, 20), (19, 10, 52), (40, 41, 83), (19, 73, 91)],
    },
    (10, "B"): {
        19: [(19, 1, 21), (40, 11, 53), (19, 41, 81), (40, 72, 92)],
        40: [(40, 1, 2), (19, 5, 21), (40, 11, 53), (19, 41, 81), (40, 72, 94)],
    },
}


def check_funding(reader, graph, arm):
    """Compare issue clocks separately within every unmarked preparation."""
    for u in (19, 40):
        book = graph.books[u]
        assert len(book) % 2 == 0
        assert all((v > 0) == (i % 2 == 0) for i, v in enumerate(book))
    a, b = (graph.nodes[u][1::2] for u in (19, 40))
    windows = graph.windows(a)
    if arm == "null":
        lo, hi = reader["phase"](a, b, windows)
        assert lo < hi
        # Half-integral midpoint of the feasible offset range.
        dates = {i: 2 * j for j, i in enumerate(a)}
        dates.update({i: 2 * j + lo + hi for j, i in enumerate(b)})
        graph.extend(dates)
    else:
        enclosed = [windows[i] for i in b if windows[i][0] >= 0 and windows[i][1] < len(a)]
        assert reader["incompatible"](enclosed)


def costs(graph, home, ranges, n):
    """Price in quarters of C. Include the order from and to the outer endpoints."""
    marks = {u: [i for i, v in zip(graph.nodes[u], graph.books[u], strict=True) if v < 0]
             for u in (19, 40)}
    assert (len(marks[19]), len(marks[40])) == (93, 93 + (n == 10))
    bounds = {u: graph.windows(seq) for u, seq in marks.items()}
    cost = {19: 0, 40: 0}
    prev, end = home, 1
    final = len(marks[home])
    for u, i, j in ranges + [(home, final, final)]:
        assert 1 <= i <= j <= len(marks[u])
        assert bounds[prev][marks[u][i - 1]][0] >= end - 1
        cost[u] += 3 if j - i == 1 else 4 * (j - i)
        prev, end = u, j
    return cost[19], cost[40]


def check():
    reader = run_path(str(HERE / "read.py"))
    data = decompress((CROSS / "words.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    selected = {}
    seen = set()
    for priority, n, marked, arm, chunks in json.loads(data):
        if marked:
            continue
        key = priority, n, arm
        assert key not in seen and len(chunks) == 6
        seen.add(key)
        # Keep distinct collector doors for the detector, pool them only for order.
        raw = ["".join(parts) for parts in zip(*chunks, strict=True)]
        for u in (19, 40):
            labels = [x for x in bytes.fromhex(raw[reader["IDS"].index(u)]) if x < 3]
            assert all(len(set(labels[i:i + 3])) == 3 for i in range(len(labels) - 2))
        graph = reader["Order"](reader["decode"](priority, raw))
        check_funding(reader, graph, arm)
        if (n, arm) not in CHAINS:
            continue
        (a, b), (c, d) = [costs(graph, u, CHAINS[n, arm][u], n) for u in (19, 40)]
        selected[key] = (a, b, c, d)
        assert selected[key] == ((248, 232, 240, 244) if n == 2 else (240, 248, 224, 259))
        threshold = 4 * (120 if n == 2 else 121)
        assert 440 > max(a, d)
        assert (threshold - a) * (threshold - d) < b * c
        assert 100 * b * c > (147 if n == 2 else 153) * (440 - a) * (440 - d)
    assert seen == set(product((False, True), range(17), ("A", "B", "null")))
    assert set(selected) == {(pr, n, arm) for pr, (n, arm) in product((False, True), CHAINS)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the chains.")
    check()
    print("1486 six purchases: both orders, two enclosures per trial, four chains verified")
