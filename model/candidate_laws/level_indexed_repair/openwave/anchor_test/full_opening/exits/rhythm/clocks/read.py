"""Only local order and matching issues to receipts, with no common clock."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, deque
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
U = run_path(str(ROOT / "relative.py"))
C, R, X = U["C"], U["R"], U["X"]
D = C["D"]
V = range(38)
MARKS = ("+20+++1", "++12+++")
RATES = (
    (21, 21, 15, 15, 15, 15, 12, 12, 12, 12, 15, 15) + (12,) * 8 + (9,) * 12 + (6,) * 6
)


class Books:
    def __init__(self, slots, pages):
        self.rows = [bytes.fromhex(pages[str(u)]) for u in V]
        self.sent = [defaultdict(list) for _ in V]
        self.got = [defaultdict(list) for _ in V]
        self.ticks = [[] for _ in V]
        for u, row in enumerate(self.rows):
            for i, b in enumerate(row, 1):
                if b >= 251:
                    self.got[u][slots[u][b - 251]].append(i)
                else:
                    self.ticks[u].append(i)
                    if (v := D[u][b - 248]) != 38:
                        self.sent[u][v].append(i)
        assert {(u, v): len(j) for u in V for v, j in self.sent[u].items()} == {
            (u, v): len(j) for v in V for u, j in self.got[v].items()
        }

    def front(self, u, i, forward):
        """Earliest reachable posting, or latest predecessor in reverse."""
        a, b = (self.sent, self.got) if forward else (self.got, self.sent)
        d = [len(row) + 1 for row in self.rows] if forward else [0] * 38
        d[u] = i
        queue = deque([u])
        while queue:
            x = queue.popleft()
            for y, row in a[x].items():
                j = bisect_left(row, d[x]) if forward else bisect_right(row, d[x]) - 1
                if 0 <= j < len(row):
                    t = b[y][x][j]
                    if (forward and t < d[y]) or (not forward and t > d[y]):
                        d[y] = t
                        queue.append(y)
        return d

    def via(self, i, route):
        """Earliest arrival on the stated sequence of paid contacts."""
        for u, v in zip(route, route[1:]):
            j = bisect_left(self.sent[u][v], i)
            i = self.got[v][u][j]
        return i

    def bracket(self, u, i, admit=False):
        # An admission is after i and before i+1 in u's local book.
        return self.front(u, i, False), self.front(u, i + int(admit), True)

    @staticmethod
    def bounds(pair, v, ticks):
        lo, hi = pair
        return bisect_right(ticks, lo[v]), bisect_left(ticks, hi[v])

    def scan(self, start, end):
        w = "".join("+" if x >= 251 else str(x - 248) for x in self.rows[11])
        return [i for i in range(start + 1, end + 1) if w[i - 7 : i] in MARKS]


def repeated(key, slots):
    """Three adjacent copies, in the signed format used by the archive."""
    rows = [bytearray() for _ in V]
    start = key
    for _ in range(14):
        inbox = [[] for _ in V]
        for u in range(key[0], 38, 2):
            n = 3 if u in (0, 1) else min(key[2][u], 3)
            for j in range(n):
                d = (key[1][u] + j) % 3
                rows[u].append(248 + d)
                if (v := D[u][d]) != 38:
                    inbox[v].append(251 + slots[v].index(u))
        for v in V:
            rows[v].extend(sorted(inbox[v]))
        key = C["step"](key)[0]
    assert key == start
    assert tuple(sum(x < 251 for x in row) for row in rows) == RATES
    assert len(rows[11]) == 30 and len(rows[32]) == 12
    return Books(slots, {str(v): (rows[v] * 3).hex() for v in V})


def cycles():
    slots, h, _ = X["initial"](1744, False, R["archive"]()[0][2])
    graph = C["census"](h, slots)
    seen = set()
    spread = [0] * 38
    for t in graph:
        k = t
        path = []
        for _ in range(14):
            path.append(k)
            k = graph[k][0]
        if k != t or t in seen:
            continue
        seen.update(path)
        st = next(k for k in path if k[3] == 0)
        name = st[-2]
        for flip in (False, True):
            g = repeated(st, [sorted(a, reverse=flip) for a in slots])
            pair = g.bracket(32, 16)
            for v in V:
                if v == 32:
                    continue
                low, high = pair[0][v], pair[1][v]
                assert 0 < low < high <= len(g.rows[v])
                a, b = g.bounds(pair, v, g.ticks[v])
                spread[v] = max(spread[v], b - a)
                if v == 25:
                    assert a == b
                    assert low in g.sent[25][32] and high in g.got[25][32]
                    assert 16 in g.sent[32][25] and g.via(16, [32, 25]) == high
                    assert g.via(low, [25, 32]) < 16
            marks = g.scan(30, 60)
            dates = [g.bracket(11, j) for j in marks]
            limits = [(lo[32] - 12, hi[32] - 12) for lo, hi in dates]
            if name == "BB":
                assert limits in ([(-4, 5)], [(4, 11)])
            else:
                assert (
                    limits
                    == {
                        "": [],
                        "A": [(-2, 11)],
                        "B": [(-4, 5)],
                        "AB": [(-4, 5), (4, 11)],
                        "AA": [(-4, 5)],
                    }[name]
                )
            if name == "AB":
                assert (marks[1] - marks[0]) % 30 == 15
                assert dates[1][1][25] - dates[0][1][25] == 6 + flip
                a, b = [bisect_left(g.ticks[25], hi[25]) for _, hi in dates]
                assert b - a == 3
                relays = [g.front(18, g.via(j, [11, 18]), True) for j in marks]
                assert [x[32] - 12 for x in relays] == [9, 13]
                a, b = [bisect_left(g.ticks[25], x[25]) for x in relays]
                assert b - a == 4
    assert len(seen) == 98
    assert max(spread) == 16 and [spread[v] for v in (11, 13, 16, 25)] == [12, 9, 10, 0]
    print("Maximum uncertainty in issues", spread)


def direct():
    counts = Counter()
    for seed, slots, _, k, label, pages, i in U["samples"]():
        if seed != 1744 or k != 2:
            continue
        g = Books(slots, pages)
        assert all(i + 4 + 12 * r in g.sent[32][25] for r in range(4))
        marks = [g.bracket(32, i + 4 + 12 * r) for r in range(4)]
        for ticks, rate in [(g.ticks[25], 9), (g.sent[25][26], 3), (g.sent[25][8], 3)]:
            pairs = [g.bounds(mark, 25, ticks) for mark in marks]
            a = pairs[0][0]
            assert pairs == [(a + rate * r,) * 2 for r in range(4)], (label, i, pairs)
        counts["windows"] += 1
        if label in ("", "A", "B", "AB", "BA"):
            for m in range(i // 12, i // 12 + 4):
                marks = g.scan(30 * m, 30 * m + 30)
                assert marks == [
                    30 * m + j for c, j in [("B", 8), ("A", 23)] if c in label
                ], (label, i, m, marks)
                for j in marks:
                    lo, hi = g.bracket(11, j)
                    assert hi[32] == 12 * m + (5 if j % 30 == 8 else 11)
                    assert lo[32] == 12 * m + (
                        -4 if j % 30 == 8 else (-2 if label == "A" else 4)
                    )
                    first = j % 30 == 8
                    reverse = slots[25][0] != 8
                    assert hi[25] == 18 * m + (
                        11 if first else (15 if label == "A" else 17) + reverse
                    )
                    assert bisect_left(g.ticks[25], hi[25]) == 9 * m + (
                        5 if first else (7 if label == "A" else 8)
                    )
                    a = [11, 0, 5, 8, 25]
                    route25 = [11, 18, 17, 26, 25] if reverse and label == "A" else a
                    route32 = (
                        [11, 0, 3, 6, 21, 32] if first and not reverse else a + [32]
                    )
                    assert g.via(j, route25) == hi[25] and g.via(j, route32) == hi[32]
                    # Require the path to include the corresponding 11 -> 18 receipt.
                    r = g.via(j, [11, 18])
                    assert g.sent[11][18][bisect_left(g.sent[11][18], j)] == 30 * m + (
                        8 if first else 25
                    )
                    assert bisect_left(g.ticks[18], r) == 12 * m + (1 if first else 7)
                    relay = g.front(18, r, True)
                    assert relay[32] == 12 * m + (
                        9 if first else (11 if label == "A" else 13)
                    )
                    assert bisect_left(g.ticks[25], relay[25]) == 9 * m + (
                        6 if first else (7 if label == "A" else 10)
                    )
                    counts["fronts"] += 1
            counts["primary"] += 1
    print(counts)
    assert counts == {"windows": 150, "primary": 114, "fronts": 640}


def signal():
    """Read the 37 grant, even when the donor threshold was overshot."""
    A = run_path(str(ROOT / "arrival.py"))
    rows = json.loads(decompress((ROOT / "arrivals.json.gz").read_bytes()))
    counts = Counter()
    for flip, cold, runs in rows:
        slots, _, _ = X["initial"](1744, flip, cold)
        for (_, _, p, (x, y)), (_, log, pages, _) in runs:
            s = R["signs"](pages, 32)
            if not x + y:
                ref = s
            if p not in ("", "A") or not y:
                continue
            q, i, *_ = log["37"]
            g = Books(slots, pages)
            t = A["first"](ref, s)
            before = g.bracket(37, i, True)
            after = g.bracket(32, t)
            assert before[1][32] <= t

            def span(ticks):
                a, b = g.bounds(before, 25, ticks)
                c, d = g.bounds(after, 25, ticks)
                return c - b, d - a

            if q in (73, 78):
                assert span(g.sent[25][26]) == ((3, 4) if p else (1, 3))
            if q == 75:
                assert span(g.sent[25][26]) == ((5, 6) if p else (3, 5))
            if q == 77:
                assert i == 152 and y in (76, 77)
                assert t == (170 if p else 162)
                assert g.bounds(before, 25, g.ticks[25]) == (113, 115)
                assert g.bounds(after, 25, g.ticks[25]) == (
                    (129, 129) if p else (123, 125)
                )
                assert span(g.sent[25][26]) == ((5, 5) if p else (3, 4))
                assert g.bounds(before, 25, g.sent[25][26]) == (38, 38)
                issue = [None] + g.ticks[25]
                if p:
                    assert g.via(i + 1, [37, 26, 25]) <= issue[116]
                    assert g.via(issue[129], [25, 32]) <= t
                else:
                    assert g.via(issue[113], [25, 26, 37]) <= i
                    assert g.via(t, [32, 25]) <= issue[126]
                a, b = (116, 129) if p else (113, 126)
                assert [
                    D[25][g.rows[25][j - 1] - 248] for j in g.ticks[25][a - 1 : b]
                ] == [26, 32, 8] * 4 + [26, 32]
            counts[p + "B", q, span(g.ticks[25])] += 1
            if q == 75:
                assert span(g.ticks[25]) == ((14, 19) if p else (10, 15))
    assert (
        sum(counts.values()) == 24
        and sum(n for (_, q, _), n in counts.items() if q == 77) == 8
    )
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cycles()
    signal()
    direct()
