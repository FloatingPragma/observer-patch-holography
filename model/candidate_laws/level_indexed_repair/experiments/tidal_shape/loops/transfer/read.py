"""Hold the A/B receipt rule fixed on C and the second shift."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "advance.py"))
H = A["H"]
L = A["L"]
V = H["V"]


def read(path):
    return json.loads(decompress(path.read_bytes()))


def cases():
    data = read(HERE.parent / "source.json.gz")
    prior = read(HERE.parent / "listener.json.gz")
    new = read(HERE / "books.json.gz")
    assert set(data) == set(prior) == set(new)
    for shift in range(3):
        for rev in (False, True):
            for arm in "ABC":
                key = L["S"][arm]
                row = data[key]
                saved = prior[key]
                kind = "moved" if shift == 1 else "collar"
                if shift == 2:
                    normal, turned = [new[key][s] for s in "01"]
                    assert (
                        turned["loss"] == normal["loss"]
                        and turned["extra"] == normal["extra"]
                    )
                    assert {**normal["words"], "27": turned["words"]["27"]} == turned[
                        "words"
                    ]
                    grants = row["collar"]["grants"].copy()
                    grants["46"] -= 2
                    grants["14"] += 2
                    row = {**row, "collar": {**normal, "grants": grants}}
                    saved = {
                        "collar": {
                            **normal,
                            "reversed": {
                                "word": turned["words"]["27"],
                                "front": turned["front"],
                            },
                        }
                    }
                w, _, _, _ = L["decode"](row, saved, kind, rev)
                yield arm, shift, rev, w, row


def train(books):
    return [case for case in books if case[0] != "C" and case[1] < 2]


def rates(books):
    contexts = set()
    for a, s, r, w, row in train(books):
        contexts.update(A["marked"](w, 9, True).values())
    return dict(
        zip(
            sorted(contexts),
            json.loads((HERE.parent / "advance.json").read_bytes())[0],
            strict=True,
        )
    )


def cones(w, row, readers):
    # Compare event order only. A frontier lists the latest receipt at each named reader in the past.
    graph = H["graph"](w, row["sink"])
    wait = {}
    edges = defaultdict(list)
    for v, ps in graph.items():
        wait[v] = len(ps)
        for p in ps:
            edges[p].append(v)
    todo = deque(k for k, n in wait.items() if n == 0)
    known = {}
    result = {(v, u): [-1] for u in readers for v in readers}
    z = (0,) * len(readers)
    while todo:
        event = todo.popleft()
        h, i = event
        base = [known[p] for p in graph[event]]
        last = list(map(max, zip(*base))) if base else list(z)
        if h in readers and w[h][i][0]:
            last[readers.index(h)] += 1
            for v, k in zip(readers, last, strict=True):
                result[h, v].append(k)
        known[event] = tuple(last)
        for v in edges[event]:
            wait[v] -= 1
            if not wait[v]:
                todo.append(v)
    assert len(known) == len(graph)
    return result


def internal(past, u, i, j, v):
    # The closed integer interval of v credits strictly between the two u receipts.
    return bisect_left(past[v, u], i), past[u, v][j]


def echo(w, row, t):
    target = ((0, 12), (1, 12), (0, 14), (1, 14), (0, 0), (1, 0), (0, 12), (1, 12))
    keys = [[], []]
    pos = []
    for i, (inc, _) in enumerate(w[5]):
        if not inc:
            continue
        pos.append(i)
        suffix = t[5, i][1]
        if len(suffix) == 9 and suffix[1:] == target and suffix[0][1] == 0:
            keys[suffix[0][0]].append(len(pos))
    out = []
    if not all(keys):
        return out
    past = cones(w, row, (5, 12, 27, 46))
    graph = H["graph"](w, row["sink"])
    for a in keys[0]:
        for b in keys[1]:
            if a >= b:
                continue
            pair = []
            for j in (a, b):
                counts = []
                i = pos[j - 1]
                for u in (12, 27, 46):
                    lo, hi = internal(past, 5, j - 1, j, u)
                    counts.append(max(0, hi - lo + 1))
                reply = graph[5, i][1]
                assert reply[0] == 12
                paired = H["earlier"](graph, (5, i - 1), reply)
                pair.append((row["start"]["5"][0] + j, paired, *counts))
            out.append(tuple(pair))
    return out


def containment(w, row, t, price):
    """All endpoints named by post-cut receipts. Seek a reversal in a fully priced subinterval."""
    limits = cones(w, row, V)
    sums = {}
    for u in V:
        vals = [(0, 0)]
        for i, (incoming, _) in enumerate(w[u]):
            if incoming:
                k = t[u, i]
                v, n = vals[-1]
                vals.append((v + price.get(k, 0), n + (k not in price)))
        sums[u] = vals

    def absolute(u, i):
        return row["start"][str(u)][0] + i

    for u in V:
        for v in V:
            if v == u:
                continue
            for a in range(1, len(sums[u]) - 1):
                lo = bisect_left(limits[v, u], a)
                if lo >= len(sums[v]) - 1:
                    break
                for b in range(a + 1, len(sums[u])):
                    hi = limits[u, v][b]
                    if sums[u][b][1] != sums[u][a][1]:
                        break
                    if hi <= lo:
                        continue
                    if sums[v][hi][1] != sums[v][lo][1]:
                        continue
                    outside = sums[u][b][0] - sums[u][a][0]
                    inside = sums[v][hi][0] - sums[v][lo][0]
                    if outside <= inside:
                        yield (
                            b - a + hi - lo,
                            u,
                            absolute(u, a),
                            absolute(u, b),
                            outside,
                            v,
                            absolute(v, lo),
                            absolute(v, hi),
                            inside,
                        )


def score_frozen(books):
    price = rates(books)
    assert len(price) == 575

    def expressions(w, row, t):
        for c in H["compare"](w, row, t):
            yield tuple(sorted((k, n) for k, n in c.items() if n))

    known = {
        q
        for _, _, _, w, row in train(books)
        for q in expressions(w, row, A["marked"](w, 9, True))
    }
    report = Counter()
    unseen = set()
    sequences = []
    echo_results = Counter()
    failures = []
    assert len(books) == 18
    for a, s, r, w, row in books:
        t = A["marked"](w, 9, True)
        if a == "C":
            # All post-cut words match A. Even the single priced bit agrees.
            assert any(
                b == "A" and j == s and v == r and u == w for b, j, v, u, _ in books
            )
            continue
        assert all(w != v for v in sequences)
        sequences.append(w)
        if s == 2:
            for q in expressions(w, row, t):
                if any(k not in price for k, n in q):
                    report["unpriced"] += 1
                else:
                    mismatch = sum(price[k] * n for k, n in q)
                    if q in known:
                        assert mismatch == 0
                        report["repeated"] += 1
                    else:
                        unseen.add(q)
                        report["new"] += 1
                        assert a == "B" and mismatch == 48
                        expected = Counter()
                        for v, lo, hi, sign in ((5, 222, 229, 1), (25, 156, 161, -1)):
                            credit = row["start"][str(v)][0]
                            for i, (inc, peer) in enumerate(w[v]):
                                credit += inc
                                if inc and credit in (lo, hi):
                                    assert peer == 12
                                if inc and lo < credit <= hi:
                                    expected[t[v, i]] += sign
                        assert dict(q) == {k: m for k, m in expected.items() if m}
                        assert {
                            h: sum(price[k] * n for k, n in q if k[0] == h)
                            for h in (5, 25)
                        } == {5: 216, 25: -168}
            conflict = min(containment(w, row, t, price))
            failures.append((a, r, conflict))
            if a == "B":
                assert conflict == (2, 25, 184, 185, 48, 3, 162, 163, 264)
                g = H["graph"](w, row["sink"])
                assert H["earlier"](g, (25, 167), (3, 127)) and H["earlier"](
                    g, (3, 130), (25, 169)
                )
        pairs = echo(w, row, t)
        assert len(pairs) == ((5 if a == "A" else 7) if s == 1 else 0)
        for early, late in pairs:
            assert early[1] and late[1]
            sign12 = late[2] > early[2]
            sign27 = late[3] < early[3]
            echo_results[sign12, sign27] += 1
            if (a, r, early[0], late[0]) == ("A", False, 244, 253):
                assert early[2:] == (2, 3, 0) and late[2:] == (3, 2, 1)
    assert report == {"repeated": 138, "new": 2, "unpriced": 32} and len(unseen) == 1
    assert echo_results == {
        (True, True): 1,
        (True, False): 3,
        (False, True): 2,
        (False, False): 18,
    }
    print("Frozen", dict(report), "first containment failures", failures)
    print("Echo directions at 12 and 27", dict(echo_results))


def necessary(unique, graphs, keys):
    """Derive all strict comparisons from two books. No launch contrasts used."""

    def receipt(j, v, count):
        w, row = unique[j]
        opening = row["start"][str(v)][0]
        pos = [i for i, (inc, _) in enumerate(w[v]) if inc]
        assert opening < count <= opening + len(pos)
        return v, pos[count - opening - 1]

    def chain(j, *path):
        events = [receipt(j, v, t) for v, t in path]
        for a, b in zip(events, events[1:]):
            assert H["earlier"](graphs[j], a, b)

    # Original B and A with one moved, both ordinary.
    chain(1, (27, 205), (5, 253), (5, 254), (5, 255), (27, 206))
    chain(4, (5, 258), (27, 207), (27, 209), (5, 259))
    late = keys[4][receipt(4, 5, 253)]
    early = keys[4][receipt(4, 5, 244)]
    assert keys[1][receipt(1, 5, 255)] == keys[4][receipt(4, 5, 259)] == late
    # Difference of the first nine gaps and three copies of the last three.
    chain(4, (25, 173), (5, 243), (5, 252), (25, 182), (25, 185), (5, 255))

    def residual(v, start):
        prices = [keys[4][receipt(4, v, start + i)] for i in range(1, 13)]
        c = Counter(prices[:9])
        for k in prices[9:]:
            c[k] -= 3
        return {k: v for k, v in c.items() if v}

    assert residual(25, 173) == {}
    assert residual(5, 243) == {early: 1, late: -1}
    windows = ((1, 27, 205, 206), (4, 5, 252, 253), (4, 5, 243, 244), (4, 27, 207, 209))
    return [(j, receipt(j, v, a), receipt(j, v, b)) for j, v, a, b in windows]


def joint(books):
    """No optimization in replay. Every interval and every order comparison is checked."""
    unique = [(w, row) for a, s, r, w, row in books if a != "C"]
    assert sum(sum(map(len, w.values())) for w, _ in unique) == 117404
    assert [len({w[u] for w, _ in unique}) for u in V] == [6, 6, 6, 6, 12]
    keys = [A["marked"](w, 9, True) for w, _ in unique]
    allkeys = sorted(set().union(*(set(t.values()) for t in keys)))
    assert len(allkeys) == 709
    graphs = [H["graph"](w, row["sink"]) for w, row in unique]
    expressions = []
    for (w, row), t in zip(unique, keys, strict=True):
        expressions.extend(H["compare"](w, row, t))
    assert len(expressions) == 528
    windows = necessary(unique, graphs, keys)

    def verify(tab, weak):
        costs, offsets = tab
        assert all(type(x) is int and x >= int(not weak) for x in costs)
        assert all(type(x) is int for x in offsets)
        price = dict(zip(allkeys, costs, strict=True))
        for c in expressions:
            assert sum(price[k] * n for k, n in c.items()) == 0
        origins = iter(offsets)
        d = []
        for graph, t in zip(graphs, keys, strict=True):
            last = {v: next(origins) for v in V}
            dates = {}
            for v, i in sorted(t):
                last[v] += price[t[v, i]]
                dates[v, i] = last[v]
            H["extend"](graph, dates, weak)
            d.append(dates)
        assert next(origins, None) is None
        return tuple(d[j][b] - d[j][a] for j, a, b in windows)

    tables = read(HERE / "joint.json.gz")
    x, n, d, y = verify(tables["strict"], False)
    assert x > n > max(d, y) and min(d, y) > 0
    print("Strict (X, N, D, Y)", x, n, d, y)
    # The cone's five boundary rays. They need only weak order. Each
    # positive combination with the strict table preserves strict order.
    for code in ("1000", "1100", "1110", "1101", "1111"):
        spans = verify(tables[code], True)
        unit = spans[0]
        assert unit > 0 and spans == tuple(unit * int(c) for c in code)
        print("Boundary", code, spans)


def check():
    books = list(cases())
    score_frozen(books)
    joint(books)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
