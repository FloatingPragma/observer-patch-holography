"""Compare signed records from opening 1486. Use --native for fresh acquisition."""

from bisect import bisect_left, bisect_right, insort
from collections import defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ARMS = HERE.parents[2] / "reply_area/three/echo/ring/pitch/transfer/list/click/arms"
PLAN = run_path(str(ARMS / "plan.py"))
IDS = PLAN["IDS"]
DIGEST = "a480660073ceabd0d23242b1028c27a3ad6d7d37e651d3aaa7a80f1954203dbd"
DATES = (14, 44, 74, 104)


def cases():
    return product((False, True), (1, 2, 3, 4), (0, 1), (0, 1), (2,), (0, 8, 23))


def orders(s, a, c, n, first):
    # Recover the unprobed part of three_probes.plan independently.
    d = (2 * a - 1) * c
    grants = {}
    for u, cost in zip(IDS[1:-1], (1, 1, 1, 1, 1 + d, 1 - d), strict=True):
        if cost:
            grants[u] = [((30 + 3 * s) * (2 if u in (8, 23) else 1), cost)]
    for j in range(60):
        if first:
            site = first if j < 15 or j >= 45 else 31 - first
        else:
            site = (8, 23)[j % 2]
        grants[site].append((80 + 6 * s + 3 * j, 1))
    return grants


def records(native=False):
    raw = decompress((HERE / "swing.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    assert [tuple(row[:6]) for row in rows] == list(cases())
    assert len({tuple(row[7]) for row in rows}) == len(rows)
    for row in rows:
        grants = orders(*row[1:6])
        assert all([g for v, _, g in row[6] if u == v] ==
                   [g for _, g in grants.get(u, [])] for u in IDS)
        assert len(row[6]) == sum(map(len, grants.values()))
    if native:
        engine = run_path(str(ARMS / "twins/exchange/three_probes.py"))
        fresh = engine["acquire"](jobs=cases(), orders=orders)
        for row, replay in zip(rows, fresh, strict=True):
            assert row == replay[:8], row[:6]
    return rows


def decode(priority, raw):
    slots = PLAN["slots"](priority)
    books = {}
    for u, near, hex_book in zip(IDS, PLAN["NEAR"], raw, strict=True):
        table = tuple(-v for v in near) + slots[u]
        books[u] = tuple(table[x] for x in bytes.fromhex(hex_book))
    return books


class Order:
    """One vertex per signed entry, including every payment to the boundary."""

    def __init__(self, books):
        self.books = books
        self.nodes = {}
        edges = self.edges = []
        sent = defaultdict(deque)
        for u, book in books.items():
            base = len(edges)
            self.nodes[u] = range(base, base + len(book))
            for i, peer in enumerate(book, base):
                edges.append([])
                if i > base:
                    edges[i - 1].append(i)
                if peer < 0 and peer != -42:
                    sent[u, -peer].append(i)
        for u, book in books.items():
            for i, peer in zip(self.nodes[u], book, strict=True):
                if peer > 0:
                    assert sent[peer, u], (peer, u)
                    edges[sent[peer, u].popleft()].append(i)
        assert not any(sent.values())
        degree = [0] * len(edges)
        for targets in edges:
            for j in targets:
                degree[j] += 1
        self.order = [i for i, n in enumerate(degree) if n == 0]
        for i in self.order:
            for j in edges[i]:
                degree[j] -= 1
                if degree[j] == 0:
                    self.order.append(j)
        assert len(self.order) == len(edges), "cycle in matched records"

    def marks(self, u, select):
        return [self.nodes[u][k] for k in select(self.books[u])]

    def windows(self, reference):
        """One-sided brackets have sentinel -1 or len(reference)."""
        low = [-1] * len(self.order)
        high = [len(reference)] * len(self.order)
        for j, i in enumerate(reference):
            low[i] = high[i] = j
        for i in self.order:
            for j in self.edges[i]:
                low[j] = max(low[j], low[i])
        for i in reversed(self.order):
            for j in self.edges[i]:
                high[i] = min(high[i], high[j])
        return list(zip(low, high))

    def extend(self, anchors):
        """Construct strict dates for all entries between integer anchors."""
        scale = len(self.order) + 1
        dates = [(min(anchors.values()) - 1) * scale] * len(self.order)
        for i in self.order:
            if i in anchors:
                assert dates[i] <= anchors[i] * scale, "inconsistent order"
                dates[i] = anchors[i] * scale
            for j in self.edges[i]:
                dates[j] = max(dates[j], dates[i] + 1)
        return dates


def receipts(book):
    return [i for i, v in enumerate(book) if v > 0]


def bursts(book):
    count = 3
    for i, v in enumerate(book):
        if v > 0:
            count = 3
        else:
            if count == 3:
                yield i
                count = 0
            count += 1


def phase(reference, other, windows):
    pairs = [windows[i] for i in other]
    return (max(a - j for j, (a, _) in enumerate(pairs) if a >= 0),
            min(b - j for j, (_, b) in enumerate(pairs) if b < len(reference)))


def check_sponsors(graph, shift, first):
    r, t = (graph.marks(u, receipts) for u in (19, 40))
    windows = graph.windows(r)
    w = [tuple(x - 2 * shift for x in windows[t[j + 2 * shift]]) for j in DATES]
    assert all(0 <= a < b < len(r) - 2 * shift for a, b in w)
    # The four inequalities per block order were selected before these runs.
    if first == 8:
        assert w[0][1] <= 16 and w[1][0] >= 46 and w[2][1] <= 72 and w[3][0] >= 101
        assert w[1][0] - w[0][1] >= 32 and w[2][1] - w[1][0] <= 24
        assert w[3][0] - w[2][1] >= 31
    elif first == 23:
        assert w[0][0] >= 10 and w[1][1] <= 41 and w[2][0] >= 76 and w[3][1] <= 107
        assert w[1][1] - w[0][0] <= 29 and w[2][0] - w[1][1] == 37
        assert w[3][1] - w[2][0] <= 30
    else:
        assert all(a < j - 1 < b for (a, b), j in zip(w, DATES, strict=True))
        graph.extend({**{i: j for j, i in enumerate(r)}, **{i: j - 1 for j, i in enumerate(t)}})
    p = graph.marks(19, lambda book: [i for i, v in enumerate(book) if v == -8])
    q = graph.marks(40, lambda book: [i for i, v in enumerate(book) if v == -23])
    assert len(p) == len(q) == 200 and phase(p, q, graph.windows(p)) == (-2, 3)
    graph.extend({**{i: 2 * j for j, i in enumerate(p)},
                  **{i: 2 * j + 1 for j, i in enumerate(q)}})
    return w


def descending(windows, p, q):
    """Two ordered secants must lie strictly above and then below p/q."""
    best_low = None
    least_high = None
    for j, (a, b) in enumerate(windows):
        lo, hi = q * a - p * j, q * b - p * j
        if best_low is not None and hi < best_low:
            return True
        if best_low is not None or (least_high is not None and lo > least_high):
            best_low = max(best_low, lo) if best_low is not None else lo
        least_high = min(least_high, hi) if least_high is not None else hi
    return False


def incompatible(windows):
    """Even a separate constant rate and phase cannot fit this book."""
    # For every i < j, (a_j - b_i)/(j-i) <= period <= (b_j - a_i)/(j-i).
    low, d = 0, 1
    high, e = windows[-1][1] - windows[0][0], len(windows) - 1
    for j, (a, b) in enumerate(windows):
        for i in range(j):
            x, y = windows[i]
            if (a - y) * d > low * (j - i):
                low, d = a - y, j - i
            if (b - x) * e < high * (j - i):
                high, e = b - x, j - i
        if low * e > high * d:
            return True
    return False


def dense(windows):
    """Return a run with at least two issue gaps per enclosing period."""
    i = 0
    for j, (a, b) in enumerate(windows):
        if j - i >= 2 * (b - windows[i][0]):
            return i, j
        if j - 2 * a < i - 2 * windows[i][0]:
            i = j
    raise AssertionError("no sufficiently dense run")


# Comparison slopes, chosen after reading the books. See the secant test.
SLOPES = {8: (3, 5), 21: (6, 5), 38: (6, 5), 23: (4, 7), 10: (7, 6), 3: (5, 4)}


def grant_overlap(positions, times, paid):
    """Count all qualifying subruns and check each includes a local grant."""
    keys = []
    count = on_start = 0
    for j, (a, b) in enumerate(times):
        # Eligible starts satisfy x - 2*a_x <= j - 2*b_j.
        limit = j - 2 * b
        count += bisect_right(keys, limit)
        insort(keys, j - 2 * a)
        # A grant at index n was logged after n entries, before entry n.
        index = bisect_right(paid, positions[j])
        last = paid[index - 1] if index else -1
        first = bisect_left(positions, last)
        if first < j and positions[first] == last:
            if first - 2 * times[first][0] <= limit:
                on_start += 1
            first += 1
        # Starting after the last grant must fail the inequality.
        assert all(x - 2 * times[x][0] > limit for x in range(first, j))
    return count, on_start


def check_clocks(graph, grants):
    marks = {u: graph.marks(u, bursts) for u in IDS}
    assert [len(marks[u]) for u in (19, 8, 23, 40)] == [200, 200, 199, 200]
    graph.extend({i: 4 * j + int(u in (8, 23))
                  for u in (19, 8, 23, 40) for j, i in enumerate(marks[u])})
    win = graph.windows(marks[19])
    readings = {}
    for u in IDS[1:]:
        full = [i for i in marks[u] if win[i][0] >= 0 and win[i][1] < len(marks[19])]
        w = [win[i] for i in full]
        if u in (21, 38, 10, 3):
            assert incompatible(w), u
        readings[u] = w
        if u == 40:
            continue
        issues = [(i, v) for i, v in zip(graph.nodes[u], graph.books[u], strict=True)
                  if full[0] <= i <= full[-1] and v < 0]
        labels = [v for i, v in issues]
        assert all(len(set(labels[j:j + 3])) == 3 for j in range(len(labels) - 2))
        times = [win[i] for i, v in issues]
        assert descending(times, *SLOPES[u]), u
        if u == 8:
            assert len(issues) == 344
            positions = [i - graph.nodes[8].start for i, v in issues]
            paid = sorted(n for u, n, g in grants if u == 8)
            counts = grant_overlap(positions, times, paid)
            i, j = dense(times)
            k, m = dense([(-b, -a) for a, b in reversed(times)])
            l, r = len(times) - 1 - m, len(times) - 1 - k
            assert 0 <= i < j < l < r < len(times)
            assert times[j][1] <= times[l][0]
            for x, y in ((i, j), (l, r)):
                assert y - x >= 2 * (times[y][1] - times[x][0]) >= 2
    return readings, counts


def grant_control(graph, grants):
    """Use the preparation only as an apparatus control, outside the clock reader."""
    books = graph.books
    residual = {}
    for u in IDS[1:-1]:
        balance = 0
        payments = {i: cost for v, i, cost in grants if v == u}
        for j, v in enumerate(books[u]):
            balance += payments.get(j, 0) + (1 if v > 0 else -1)
            if u in (8, 23):
                assert 0 <= balance <= 3
        residual[u] = balance
    assert (len(receipts(books[19])), len(receipts(books[40]))) == (115, 116)
    for target, weights in ((19, (18, 7, 3, 2, 3, 7)), (40, (2, 3, 7, 18, 7, 3))):
        h = dict(zip(IDS[1:-1], weights, strict=True))
        h.update({42: 0, 19: 40 * int(target == 19), 40: 40 * int(target == 40)})
        total = sum(h[u] * cost for u, _, cost in grants)
        error = 0
        for u, near in zip(IDS, PLAN["NEAR"], strict=True):
            issued = [-v for v in books[u] if v < 0]
            if u in (19, 40):
                total += sum(h[v] for v in issued)
            else:
                assert sum(h[v] for v in near) == 3 * h[u]
                assert all(issued[i] == issued[i - 3] for i in range(3, len(issued)))
                error += sum(h[v] - h[u] for v in issued)
        carried = sum(h[u] * value for u, value in residual.items())
        assert total + error - carried == 40 * len(receipts(books[target]))
        assert carried in ((12, 16) if target == 19 else (24, 28))


def check(native=False):
    proof = run_path(str(HERE / "duration.py"))
    totals = defaultdict(list)
    eligible = at_start = 0
    for row in records(native):
        graph = Order(decode(row[0], row[7]))
        grant_control(graph, row[6])
        check_sponsors(graph, row[1], row[5])
        readings, (count, on_start) = check_clocks(graph, row[6])
        eligible += count
        at_start += on_start
        for u, windows in readings.items():
            totals[u].append(proof["duration"](windows))
    assert (eligible, at_start) == (425680, 1360)
    for u, bound in proof["EXPECTED"].items():
        inner, outer, widths = zip(*totals[u])
        assert (min(inner), max(outer), max(widths)) == bound, u


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the evidence.")
    check("--native" in sys.argv)
    print("1486: 96 signed comparisons, six tests of steady issue clocks and two enclosures at 8")
