"""Read the three-grant rotations from the two-sided books, without scheduler dates."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import sys

H = run_path(str(Path(__file__).with_name("peer_pulse_read.py")))
K, L, V, P, Z, X, Y = (H[k] for k in ("K", "L", "V", "P", "Z", "X", "Y"))
W = L["W"]
PHASE = "d55d7e4f745da80c91bded79e5343cd8c53a0a74dadf8fcbf673e114c8ebdc22"
LEFT, RIGHT, MEET = (221, 176, 2), (221, 178, 2), (16, 7, 1)


def roster(chart):
    return {u: ([-1 if x == 6452 else x for x in d], p) for u, (d, p) in chart.items()}


def preparation(chart, row):
    pages, versions = defaultdict(bytearray), {}
    for (u, page, dose), v in row["actions"]:
        assert dose == 1
        assert versions.setdefault(u, page-len(pages[u])) + len(pages[u]) == page
        pages[u].append(chart[u][0].index(v))
        # A paid turn at 229 can point to the collector. No resident there
        # writes a credit. The issuing journal still advances.
        if v != 6452:
            pages[v].append(3+chart[v][1].index(u))
    assert {str(u): word.hex() for u, word in pages.items()} == row["paid"]
    W["C"]["R"]["local_clocks"](roster(chart), W["join"](row["paid"], row["books"]))


def panels(chart, row):
    """Only follow a receipt to an issue caused by its intake."""
    preparation(chart, row)
    assert row["prefix"] == {}
    adj = defaultdict(list)
    for a, b, label, _ in K["edges"](chart, row):
        adj[a].append((b, label))
    return adj


def path(adj, first, last):
    """There must be exactly one forward path between consecutive waypoints."""
    ways = {first: Counter()}
    queue = [first]
    for a in queue:
        if a == last:
            continue
        for b, label in adj.get(a, ()):
            if b in ways:
                if ways[b] is not None:
                    ways[b] = None
                    queue.append(b)
            else:
                queue.append(b)
                ways[b] = None if ways[a] is None else ways[a] + Counter([label])
    assert ways.get(last) and max(ways[last].values()) == 1
    return ways[last]


def span(adj, *marks):
    total = Counter()
    for a, b in zip(marks, marks[1:]):
        total.update(path(adj, a, b))
    return total


def earlier(chart):
    """Calibrate g independently of the rotations and the series."""
    old = P["new_cases"](chart, "memory", V["FIRST"])
    subset = {k: row for k, row in old.items() if not row.get("prefix")}
    times = V["calibrate"](chart, subset)
    six = P["new_cases"](chart, "paired", K["PAIRED"])
    assert len(K["crossing"](chart, six, times)) == 12
    return {n: Counter(t) for n, t in times.items()}


def check_pair(chart, paths):
    # The right arm never changes. The left changes only on receiving
    # the second payment from 221 and forwarding it to 223.
    a, b = paths[176]
    assert paths[270] == (a, b)
    c, d = paths[178]
    assert b == d
    before, = (a-c).elements()
    after, = (c-a).elements()
    assert before[:4] == (221, 176, (221,), 223)
    assert before[:-2] == after[:-2] and before[-1] == after[-1]
    extra = bytes([3+chart[176][1].index(221)]).hex()
    assert after[-2] == (extra+before[-2][0], before[-2][1])


def rotations(chart, rows, times):
    counts = Counter()
    firsts = [270, 176, 178]
    for j in range(9):
        for s in range(5):
            n = 1+j+s
            for t in range(max(n-1, 1), min(n+1, 13)+1):
                paths = {}
                others = []
                for i, first in enumerate(firsts):
                    row = rows[f"{j}/{s}/{t}/{first}"]
                    assert row["grants"] == [[221, 11+i, 3]]
                    adj = panels(chart, row)
                    issues = [(u,) for u in firsts[i:]+firsts[:i]]
                    word = [*issues, 176, 178, 270, *issues]
                    if j >= 5:
                        word.extend([176, (first,)])
                    opening = K["opening"]
                    opening(chart, row, 221, *word)
                    assert len(row["books"]["221"]) == 2*len(word)
                    opening(chart, row, 270, 221, (221,), 221, (327,))
                    opening(chart, row, 16, *((7, 29, (7,)) if t == n else (7 if t < n else 29, (7,))))
                    assert path(adj, X, Y) == times[t]
                    counts[t-n, j >= 5] += 1
                    others.append({h: w for h, w in row["books"].items() if h != "221"})
                    if t == n:
                        paths[first] = (span(adj, LEFT, X, Y, MEET), path(adj, RIGHT, MEET))
                        if j >= 5:
                            # Both arms have a common continuation to the extra receipt.
                            assert path(adj, MEET, (221, first, 3))
                assert (others[0] == others[1] == others[2]) == (j < 5)
                if paths:
                    check_pair(chart, paths)
    assert sum(counts.values()) == len(rows) == 399
    assert (counts[0, False]+counts[0, True], sum(counts[i, True] for i in (-1, 0, 1))) == (135, 177)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    chart, *_ = Z["inputs"]()
    rotations(chart, P["new_cases"](chart, "phase", PHASE), earlier(chart))
    print("399 openings, 135 meetings, 177 late payments. One changed passage at 176.")
