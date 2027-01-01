"""Which clock can recover the missing interval at 29? Bounded Level 202, U57."""

from bisect import bisect_right
from collections import deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


LAW = Path(__file__).resolve().parents[2]
TRAFFIC = LAW / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/"
    "repeated/intervals/turns/relay/occupied/insert/traffic"
)
LOOP = TRAFFIC / "prefix/loop_work"
BOOKS = "7e5f72e6dfba57ec5f25c8fe0d7988ed10ee457e75ac9022432dd40b4ca6f6d1"
ARMS = "be22f0d30d65ab0327c33bb47f6d4b4894131f6133e4ee530d1fe45c62c6223e"
PEERS = (14, 29, 48, 54, 75)


def read(file, digest):
    raw = decompress(file.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def expected(x, y):
    # Credit reports at 16 before #92, then on #92, #93, #94, #95.
    return [
        {14: 277, 29: 239, 48: 182},
        {14: 277 + 2*x, 29: 240 + x + y, 48: 182 + y},
        {29: 243 + x + y, 75: 144},
        {14: 284 - 2*x, 48: 188 - 2*y, 54: 159 - 2*y, 75: 146 - 2*y},
        {75: 149},
    ]


def dates(e):
    return [257 + e, 258 + e, 261 + e, 264 + e, 267 + e]


class Payments:
    """Finite prefixes ending at a selected event on observer 16's clock."""

    def __init__(self, words, roster, opening, sink):
        self.words = {int(u): bytes.fromhex(w) for u, w in words.items()}
        self.opening = {u: opening[str(u)][2] for u in (16, *PEERS)}
        self.receipts = {}
        outbound, inside = {}, 0
        for u, w in self.words.items():
            sends, receipts = [[], [], []], []
            for i, c in enumerate(w):
                if c < 3:
                    sends[c].append(i)
                else:
                    assert c <= 5
                    receipts.append(i)
            self.receipts[u] = receipts
            for v, seq in zip(roster[str(u)][0], sends, strict=True):
                if v != sink and seq:
                    assert (u, v) not in outbound
                    outbound[u, v] = deque(seq)
                    inside += len(seq)
        self.number = inside
        self.parents = {}
        for v, seq in self.receipts.items():
            sources = roster[str(v)][1]
            self.parents[v] = []
            for i in seq:
                u = sources[self.words[v][i] - 3]
                self.parents[v].append((u, outbound[u, v].popleft()))
        assert not any(outbound.values())
        self.size = dict.fromkeys(self.words, 0)
        self.active = set()

    def past(self, tick):
        # A causal past contains an initial segment of each local word.
        n = tick - self.opening[16]
        assert n > self.size[16]
        i = self.receipts[16][n-1]
        todo, size, active = deque([(16, i)]), self.size, self.active
        while todo:
            v, end = todo.popleft()
            active.add(v)
            n = bisect_right(self.receipts[v], end)
            if n > size[v]:
                todo.extend(self.parents[v][size[v]:n])
                size[v] = n
        assert size[16] == tick - self.opening[16]
        return size.copy(), active.copy()

    def chain(self, tick, path):
        # Trace the last available receipt on the indicated route, working backwards.
        assert path[-1] == 16
        i = self.receipts[16][tick - self.opening[16] - 1]
        for u, v in reversed(list(zip(path, path[1:]))):
            n = bisect_right(self.receipts[v], i)
            i = next(j for h, j in reversed(self.parents[v][:n]) if h == u)
        s = path[0]
        return self.opening[s] + bisect_right(self.receipts[s], i)


def measured(row, e, x, y):
    """Identify the original echo by the pair of matched door ordinals."""
    i, j = (row["initial"][u] for u in ("16", "29"))
    a, b = (row["journal"][u] for u in ("16", "29"))
    outgoing, returning = a[i+3], a[i+5]
    assert outgoing["contact"][1:] == [0, 86]
    assert returning["contact"][1:] == [1, 92]
    receipt, = (p for p in b if p.get("contact") == outgoing["contact"])
    reply, = (p for p in b if p.get("contact") == returning["contact"])
    assert receipt == b[j+1+x] and reply == b[j+2+x+y]
    assert receipt["latestForeignCredit"] == outgoing["clock"]["credit"] == 256 + e
    assert returning["clock"]["credit"] == 258 + e
    assert receipt["clock"]["credit"] == 240 + x
    assert reply["clock"]["credit"] == returning["latestForeignCredit"] == 240 + x + y
    assert reply["clock"]["credit"] - receipt["clock"]["credit"] == y
    assert a[i+4]["latestForeignCredit"] == 239


def assess(archive, base):
    total = 0
    for e in (0, 1):
        histories = {}
        fixed, mixed, supports = {}, None, {}
        for x, y in product((0, 1), repeat=2):
            row = archive[f"{e}/{x}/{y}"]
            measured(row, e, x, y)
            if x+y == 1:
                if mixed is not None:
                    assert mixed == row["journal"]["16"]
                mixed = row["journal"]["16"]
            g = Payments(row["words"], base["roster"], base["opening"], base["sink"])
            total += g.number
            for u, word in g.words.items():
                if u not in (14, 29, 48):
                    assert fixed.setdefault(u, word) == word
            # Immediately preceding receipt through the fourth return, inclusive.
            snapshots = {}
            for t in range(257, 268):
                size, active = g.past(t+e)
                # Every contributing observer has a suffix receipt. Any older
                # reading from the same observer is therefore dominated.
                assert {u for u in size if size[u]} == active
                assert supports.setdefault(t, active) == active
                snapshots[t] = size
            histories[x, y] = snapshots
            for tick, claims in zip(dates(e), expected(x, y), strict=True):
                for v, claim in claims.items():
                    assert snapshots[tick-e][v] + g.opening[v] == claim
            assert g.chain(258+e, [14, 29, 16]) == 277 + 2*x
            assert g.chain(258+e, [48, 29, 16]) == 182 + y
            assert g.chain(264+e, [75, 48, 29, 16]) == 146 - 2*y
            assert g.chain(264+e, [75, 54, 33, 16]) == 141
            assert g.chain(264+e, [54, 75, 48, 29, 16]) == 159 - 2*y
            anchor = g.parents[16][258+e-g.opening[16]-1][1]
            ordinal = g.words[29][:anchor+1].count(1)
            assert row["journal"]["16"][-2]["contact"][1:] == [1, 92]
            assert anchor + sum(base["opening"]["29"][2:4]) + 1 == row["initial"]["29"]+2+x+y
            for k in range(4):
                t = 258 + 3*k
                pos = g.receipts[16][t+e-g.opening[16]-1]
                assert g.words[16][pos] == 4 and base["roster"]["16"][1][1] == 29
                issue = g.parents[16][t+e-g.opening[16]-1]
                i = issue[1]
                assert issue[0] == 29 and g.words[29][i] == 1
                assert g.words[29][:i+1].count(1) == ordinal+k

        for (x, y), rows in histories.items():
            B = rows[258][29] + g.opening[29] - 240
            D = rows[264][75] - rows[261][75]
            assert D in (0, 2)
            recovered_y = 1 - D//2
            assert (B-recovered_y, recovered_y) == (x, y)

        for t in range(257, 268):
            changed = {u for u in supports[t]
                       if len({v[t][u] for v in histories.values()}) > 1}
            if t in (257, 267):
                assert not changed
            elif t < 261:
                assert changed == {14, 29, 48}
            elif t < 264:
                assert changed == {29}
            elif t == 264:
                assert changed == {14, 48, 54, 75}
            elif t == 265:
                assert changed == {14, 48, 75}
            else:
                assert t == 266 and changed == {48, 75}
            distinguishing = {u for u in supports[t] if u % 2 and
                              histories[0, 1][t][u] != histories[1, 0][t][u]}
            assert distinguishing == ({75} if 264 <= t <= 266 else set())
    return total


def native(panel):
    """Register one peer at a time. Compare the full suffix to the unmodified archive."""
    lab = run_path(str(LOOP / "priority.py"))
    count = 0
    for peer in (29, 75):
        logs = {}
        for idx, reverse, name, src in lab["BASE"]["peer_sources"](peer):
            if name not in panel:
                continue
            assert idx[16] == 0 and idx[peer] == peer
            offsets = src.credit + src.debit
            for e in (0, 1):
                start = lab["cut"](src, idx, reverse, e)
                mixed = None
                groups = {}
                for x, y in product((0, 1), repeat=2):
                    key = f"{e}/{x}/{y}"
                    b, _ = lab["finish"](start, idx, reverse, x, y)
                    actual = {
                        str(int(idx[u])): b.words(u)[int(offsets[u]):].tobytes().hex()
                        for u in (b.credit + b.debit > offsets).nonzero()[0]
                        if u != b.a.sink
                    }
                    assert actual == panel[name][key]["words"]
                    front = b.front[0, :b.credit[0]].tolist()
                    assert logs.setdefault((name, key), front) == front
                    for tick, claims in zip(dates(e), expected(x, y), strict=True):
                        if peer in claims:
                            assert front[tick-1] == claims[peer]
                    tag = x+y if peer == 29 else y
                    assert groups.setdefault(tag, front) == front
                    if x + y == 1:
                        if peer == 29:
                            current = list(b.journal(0))
                            if mixed is not None:
                                assert mixed == current
                        else:
                            current = front
                            if mixed is not None:
                                changed = [i+1 for i, (u, v) in enumerate(zip(
                                    mixed, current, strict=True)) if u != v]
                                assert changed == [264+e, 265+e, 266+e], changed
                        mixed = current
                    count += 1
        assert len(logs) == 16
        print(f"Registered {peer} in both orders", flush=True)
    assert count == 64
    return count


def mixtures(archive):
    """Check integer censuses against the four archived pairs of actual endpoint dates."""
    for e in (0, 1):
        readings = {}
        for x, y in product((0, 1), repeat=2):
            row = archive[f"{e}/{x}/{y}"]
            i, j = (row["initial"][u] for u in ("16", "29"))
            b = row["journal"]["16"][i+5]["latestForeignCredit"] - 240
            first = row["journal"]["29"][j+1+x]["clock"]["credit"]
            g = expected(x, y)
            d = g[3][75] - g[2][75]
            readings[x, y] = b, d, first
        n = 16
        for a in range(n+1):
            for c in range(n-a+1):
                for p in range(n+1):
                    weights = a, p-c, n-a-p, c
                    assert (min(weights) >= 0) == (c <= p <= n-a)
                    if min(weights) >= 0:
                        rows = list(zip(weights, readings.values(), strict=True))
                        assert sum(w for w, (b, _, _) in rows if b == 0) == a
                        assert sum(w for w, (b, _, _) in rows if b == 2) == c
                        assert sum(w for w, (_, d, _) in rows if d == 0) == p
                        assert sum(w for w, (_, _, t) in rows if t == 241) == n-a-p+c


def check(with_native=False):
    panel = read(LOOP / "earlier.json.gz", ARMS)
    books = read(TRAFFIC / "books.json.gz", BOOKS)
    assert set(panel) == set(books) == {"3,3,0,0,0", "4,0,1,0,1"}
    one, two = panel.values()
    assert len(one) == len(two) == 8
    assert all(one[key]["words"] == two[key]["words"] for key in one)
    mixtures(one)
    mixtures(two)
    deliveries = sum(assess(panel[a], books[a]) for a in panel)
    assert deliveries == 608464
    print("16 histories,", deliveries, "matched payments, sole distinguishing peer 75", flush=True)
    if with_native:
        print(native(panel), "native copies checked")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Run with assertions and optionally --native")
    check(bool(sys.argv[1:]))
