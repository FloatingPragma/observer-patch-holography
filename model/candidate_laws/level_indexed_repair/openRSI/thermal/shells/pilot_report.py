"""Date reports by a local book. Independently replay all payments and grants."""

from bz2 import decompress
import json
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_pilot_report.py"))
G, S, Q = A["G"], A["S"], A["Q"]
P, K = A["P"], A["K"]
unpack = S["L"]["unpack"]
DIGEST = "4804e63166bbdb976312767f2207d882f1c38be60ba895d234448f05fe011295"


def data(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def date(word, rev, bit):
    """Only the local tape at 6046. No source, trigger, launch phase or path length."""
    pilot, signal = (3, 5) if rev else (5, 3)
    i = next(
        (i for i, k in enumerate(word) if k % 8 == signal and (k >> 3) & bit), None
    )
    if i is None:
        return None
    start = max((k + 1 for k in range(i) if word[k] % 8 < 3), default=0)
    end = next(k for k in range(i + 1, len(word)) if word[k] % 8 < 3)
    ticks = [k for k in range(end) if word[k] % 8 == pilot]
    assert sum(k >= start for k in ticks) == 1 and (ticks[-1] < i) == rev
    return len(ticks)


def preparations():
    # Cash, next door, received bits and local credit at the end of each batch.
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    labelled = G["data"](Q["FILE"], G["P"]["DIGEST"])
    assert links[K].count(sink) == 2 and P in links[K]
    assert sorted(links[P]) == [5803, 6249, 6295]
    for rev in (False, True):
        flag, mute, sites, low, pre, series = labelled[2 * int(rev)]
        assert flag == rev and not mute and sites == [1830, 4160, 2420, 1322, 572]
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        graph = links, slots, rev
        bits = dict(zip(sites, [1, 2, 4, 8, 16], strict=True))
        state = {u: (int(u not in loads), hand[u], bits.get(u, 0), 0) for u in links}

        def batch(state, grants, posts):
            entries = unpack(posts)
            assert len(posts) == len(entries)
            for u in set(grants) | entries.keys():
                cash, d, m, c = state[u]
                cash += grants.get(u, 0)
                for k in entries.get(u, b""):
                    if k % 8 < 3:
                        assert k == 8 * m + d and cash > 1
                        d = (d + 1) % 3
                        cash -= 1
                    else:
                        cash += 1
                        c += 1
                        m |= k >> 3
                assert cash in (0, 1)
                state[u] = cash, d, m, c

        batch(state, menu["low"], low)
        for group, posts in zip(A["R"]["common"](), pre, strict=True):
            batch(state, Counter(group), posts)
        sources = {}
        for h, step, tests in series:
            if h not in A["PANEL"]:
                continue
            source = state.copy()
            batch(source, Counter() if h is None else Counter([h]), step)
            assert tests[0][0] == 0
            sources[h] = source, unpack(tests[0][2])
        assert list(sorted(h for h in sources if h)) == [1350, 1852, 3633, 4230]
        yield rev, graph, sources, series


def replay(graph, source, book, launch, cuts):
    """Independent sparse service. Indices check mechanics only, never date a signal."""
    links, slots, rev = graph
    states = {u: list(source[u]) for u in book}
    for u, n in launch.items():
        states[u][0] += n
    assert all(u % 2 for u in launch)
    active = set(launch)
    due = set()
    grants = {(u, i): n for u, i, n in cuts}
    assert len(grants) == len(cuts)
    pos = Counter()
    rank = defaultdict(list)
    layer = 0

    def post(u, k):
        assert book[u][pos[u]] == k
        pos[u] += 1
        rank[u].append(layer)

    while active:
        layer += 1
        sends = defaultdict(list)
        for u in active:
            assert u % 2 == layer % 2
            cash, d, m, c = states[u]
            for _ in range(min(3, cash - 1)):
                v = links[u][d]
                post(u, 8 * m + d)
                if v in links:
                    sends[v].append((u, m))
                cash -= 1
                d = (d + 1) % 3
            states[u] = [cash, d, m, c]
        changed = set(sends) | active
        for v, arrivals in sends.items():
            for u, m in sorted(arrivals, reverse=rev):
                post(v, 8 * m + 3 + slots[v].index(u))
                states[v][0] += 1
                states[v][2] |= m
                states[v][3] += 1
        # Local grants can follow a receipt block or a completed issue block.
        for u in changed:
            states[u][0] += grants.pop((u, pos[u]), 0)
        # An idle other lane can still have an outstanding purchase.
        active, due = (
            due | {v for v in sends if states[v][0] > 1},
            {u for u in active if states[u][0] > 1},
        )
        if not active and due:
            layer += 1
            active, due = due, set()
    assert not grants and dict(pos) == {u: len(w) for u, w in book.items()}
    assert all(0 <= s[0] <= 1 for s in states.values())
    return rank


def first(word, slot, bit):
    return next(i for i, w in enumerate(word) if w % 8 == slot and (w >> 3) & bit)


def trace(graph, book, rank, path, bit):
    links, slots, _ = graph
    # Identify both ends by matching the ordinal along this directed door.
    legs = []
    for u, v in pairwise(path):
        out = links[u].index(v)
        inc = 3 + slots[v].index(u)
        i = first(book[u], out, bit)
        j = first(book[v], inc, bit)
        assert sum(w % 8 == out for w in book[u][:i]) == sum(
            w % 8 == inc for w in book[v][:j]
        )
        assert book[u][i] >> 3 == book[v][j] >> 3 and rank[u][i] == rank[v][j]
        legs.append((v, j, rank[v][j]))
    return legs


def end(rank, u, index):
    return rank[u].index(rank[u][index]) + rank[u].count(rank[u][index])


def odds(triple):
    a, b, c = triple
    assert a < b < c
    return F(b - a, c - b)


def ratios(values):
    for x in (3070, 2897):
        x10, x8 = (odds(values[h, 3251]) for h in (4230, 3633))
        y = [odds(values[h, x]) for h in (4230, 3633, 1350)]
        assert (y[1] - y[2]) / (y[0] - y[1]) == 4
        predicted = G["predict"](x10, x8, *y)
        assert predicted == odds(values[1350, 3251]) == F(2, 29)
        print(x, "predicts", predicted)


DATES = {
    4230: ((19, 24, 55), (17, 53, 56), (16, 56, 58)),
    3633: ((19, 23, 54), (17, 52, 55), (16, 55, 57)),
    1350: ((19, 21, 50), (17, 48, 51), (16, 51, 53)),
}
DATES[None] = DATES[4230]
DATES[1852] = DATES[1350]


def check_row(graph, sources, row):
    h, n, x, credit, late, grants, posts = row
    source, plain = sources[h]
    book = unpack(posts)
    assert len(book) == len(posts)
    launch = {K: n}
    if credit:
        launch[2893] = 1
    rank = replay(graph, source, book, launch, [(u, k, 3) for u, k in grants])
    reading = date(book[P], graph[2], 1)
    if not x:
        assert not grants and reading is None
        return book, None
    path = A["ROUTE"][x]
    idx = next(
        i
        for i, k in enumerate(book[x])
        if k % 8 >= 3
        and sum(v % 8 >= 3 for v in book[x][: i + 1]) + source[x][3] == credit
    )
    trigger = idx + int(late)
    assert book[x][: trigger + 1] == plain[x][: trigger + 1]
    if late:
        assert book[x][trigger] % 8 < 3
    legs = trace(graph, book, rank, path, 1)
    assert sorted(grants) == sorted(
        [[x, trigger + 1]] + [[u, end(rank, u, i)] for u, i, _ in legs[:-1]]
    )
    step = rank[x][idx]
    expected = step + 1 + 2 * int(late and credit != A["FIRST"][x] + 2)
    assert [t for _, _, t in legs] == list(range(expected, expected + len(legs)))
    assert reading == (legs[-1][2] + 1) // 2
    return book, reading


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "PILOT_REPORT_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = data(A["FILE"], DIGEST)
    for (rev, graph, sources, series), (flag, rows) in zip(
        preparations(), raw, strict=True
    ):
        expected = [[h, *s] for h in A["PANEL"] for s in A["settings"](h)]
        assert (
            rev == flag and [row[:5] for row in rows] == expected and len(rows) == 109
        )
        values = defaultdict(list)
        books = {}
        pilot = None
        for row in rows:
            h, n, x, c, late = row[:5]
            book, k = check_row(graph, sources, row)
            books[h, n, x, c, late] = book
            if x:
                if n == 216 and not late:
                    values[h, x].append(k)
                i = c - A["FIRST"][x]
                assert k == DATES[h][(3251, 3070, 2897).index(x)][i] + int(
                    late and i < 2
                )
            elif not c:
                if pilot is None:
                    pilot = book
                assert book == pilot and len(pilot) == 213
                assert not any(w & 8 for words in book.values() for w in words)
            else:
                plain = sources[h][1]
                assert book == pilot | plain and not pilot.keys() & plain.keys()
        ratios(values)
        print("reverse", rev, "99 reports, 10 controls")
        panel(graph, series, pilot, values)
        stored(graph, sources, books)


def panel(graph, series, pilot, values):
    # Every enrolled route realizes the shortest possible contact depth.
    links, slots, _ = graph
    dist = {P: 0}
    queue = deque([P])
    while queue:
        u = queue.popleft()
        for v in slots[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    paths = A["ROUTE"]
    for x, path in paths.items():
        assert len(path) == 1 + dist[x]
        assert all(v in links[u] for u, v in pairwise(path))
    totals = Counter()
    labels = {}
    dates = {}
    for h, step, tests in series:
        pulse = unpack(tests[0][2])
        extra = unpack(step)
        assert not pilot.keys() & (pulse.keys() | extra.keys())
        assert not paths.keys() & extra.keys()
        contacts = S["contacts"](pulse, links, slots)
        streams = {u: iter(row) for u, row in contacts.items()}
        path = [2893]
        while (v := next(streams[path[-1]], None)) is not None:
            assert v > 0 and next(streams[v]) == -path[-1]
            path.append(v)
        assert path[-1] == 3422 and all(next(s, None) is None for s in streams.values())
        length = len(path) - 1
        totals[length] += 1
        if h is not None:
            labels[h] = length
        for x, corridor in paths.items():
            triggers = [i for i, u in enumerate(path) if u == x]
            assert len(triggers) == 3
            assert set(pairwise(path[: triggers[-1] + 1])).isdisjoint(
                pairwise(corridor)
            )
            assert all(pulse[x][2 * j] & 8 for j in range(3))
            forecast = [(i + dist[x] + 1) // 2 for i in triggers]
            assert forecast == values[{91: 4230, 89: 3633, 81: 1350}[length], x]
            if x == 3251:
                dates[h] = forecast[1] - forecast[0]
    assert totals == {91: 43, 89: 3, 81: 90}
    price = run_path(str(HERE / "donor_price.py"))
    a, b, _ = price["certificate"](links, labels)

    def mean(d):
        return sum(d[h] * dates[h] for h in d)

    gap = mean(b) - mean(a)
    assert gap == F(
        429342951329998427618718804131157, 162644438981130219663045923724424
    )
    print("Matched price difference in pilot marks", float(gap))


def stored(graph, sources, books):
    slots = graph[1]
    assert sources[None][1] == sources[4230][1]
    changes = [u for u, s in sources[None][0].items() if s != sources[4230][0][u]]
    assert changes == [4230]
    assert sources[None][0][4230][0] == 0 and sources[4230][0][4230][0] == 1
    for setting in A["settings"](None):
        off, on = (books[h, *setting] for h in (None, 4230))
        assert all(off[u] == on[u] for u in (P, K, 5803))

    def pairs(w):
        c = 17
        answer = []
        for a, b in pairwise(w):
            c += int(a % 8 >= 3)
            if c > 60 and a % 8 >= 3 and b % 8 >= 3:
                assert {slots[3251][k % 8 - 3] for k in (a, b)} == {3072, 3434}
                answer.append(c)
        return answer

    for credit in (18, 19, 20):
        for h, expected in ((None, 61), (4230, 64)):
            book = books[h, 216, 3251, credit, False]
            assert pairs(book[3251]) == [expected]
            pay = sum(k % 8 < 3 for k in book[4230])
            assert len(book[4230]) - pay == 4 and pay == 3 + int(h is not None)
    for n, late in ((180, False), (216, True)):
        assert not pairs(books[4230, n, 3251, 19, late][3251])


if __name__ == "__main__":
    check()
