"""Verify the paid paths against the ordinary chart and recompute each moving sum."""

from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
SOURCE = run_path(str(PARENT / "read.py"))
METHOD = run_path(str(HERE / "bounds.py"))
LAB = run_path(str(PARENT.parents[1] / "far_flight.py"))["LAB"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def replay(graph, ready, absolute, past, grants, record):
    h = ready.copy()
    lane = record["start_lane"]
    assert lane in (0, 1)
    words = defaultdict(bytearray)
    clocks = past.copy()
    offers = Counter(grants)
    ticket = []
    sinks = 0
    while offers:
        transfers = []
        for u, n in list(offers.items()):
            if u % 2 != lane:
                continue
            for _ in range(min(3, n)):
                k = h[u]
                h[u] = (k + 1) % 3
                v = graph[u][k]
                offers[u] -= 1
                words[u].append(248 + k)
                clocks[u, 0] += 1
                if v not in graph:
                    sinks += 1
                else:
                    transfers.append((u, v, clocks[u, 0]))
            if not offers[u]:
                del offers[u]
        for u, v, i in sorted(transfers):
            offers[v] += 1
            words[v].append(251 + sorted(x for x in graph[v] if x in graph).index(u))
            clocks[v, 1] += 1
            ticket.append((u, v, i, clocks[v, 1]))
        lane = 1 - lane
    assert lane == record["end_lane"]
    assert len(ticket) + sinks == record["issues"] and sinks == sum(grants.values())
    assert len(words) == len(record["books"])
    for u, raw in words.items():
        debit, credit, expected = record["books"][str(u)]
        assert expected == raw.hex()
        for side, value in enumerate((debit, credit)):
            old = value - past[u, side]
            assert old >= 0 and absolute.setdefault((u, side), old) == old
    # Absolute origins are copied from the local books. Adjacent trials
    # must agree on them after subtracting the intervening payments.
    ticket = [(u, v, d + absolute[u, 0], c + absolute[v, 1]) for u, v, d, c in ticket]
    return h, clocks, ticket


def path(ticket, origin, n):
    result = [origin]
    for u, v, _, _ in ticket[:n]:
        assert result[-1] == u
        result.append(v)
    assert len(result) == n + 1
    return result


def scores(graph, route, w, r):
    trail = Counter()
    values = []
    for u, v in zip(route, route[1:]):
        trail[u] = (trail[u] + w[u] - w[v]) % 9
        near = METHOD["neighbourhood"](graph, v, r)
        outside = {k: j for k, j in trail.items() if j and k not in near}
        reading = (w[v] + sum(trail[k] for k in near)) % 9
        assert (reading + sum(outside.values())) % 9 == w[route[0]]
        values.append((reading, outside))
    return values


def shortest(graph, x):
    assert x[0] not in METHOD["neighbourhood"](graph, x[-1], len(x) - 2)


def ordinary(graph, ready, absolute, meters):
    records = load(HERE / "books.json.gz")

    def query(tag, grants, base=None):
        if base is None:
            front, h, clock = 0, ready, Counter()
        else:
            front, h, clock = base
        assert records[tag]["start_lane"] == front
        return replay(graph, h, absolute, clock, grants, records[tag])

    warm, clock, _ = query("prime", {466: 6, 467: 10})
    base = records["prime"]["end_lane"], warm, clock
    pair = query("pair", {466: 1, 467: 1}, base)[2]
    for flip, tag in enumerate(("plus", "minus")):
        start = 466 ^ flip
        sign = 3 + 3 * flip
        tickets = query(tag, {start: 1}, base)[2]
        route = path(tickets, start, 5)
        assert route == [u ^ flip for u in (466, 301, 312, 291, 294, 293)]
        shortest(graph, route)
        assert [t for t in pair if t[0] in route[:-1]][:5] == tickets[:5]
        cold = path(query("cold_" + tag, {start: 1})[2], start, 4)
        for w in meters:
            assert [w[v] for v in route[:5]] == [sign] * 5 and w[route[5]] != sign
            assert scores(graph, route, w, 1) == [(sign, {})] * 5
        assert len(set(cold)) < 5 or any(meters[0][v] != sign for v in cold)
        print(tag, "single and joint", tickets[:5])
    first = records["first"]
    h, c, _ = query("first", {5673: 1})
    ticket = query("second", {5673: 1}, (first["end_lane"], h, c))[2]
    route = path(ticket, 5673, 6)
    assert route == [5673, 5736, 5713, 5718, 5717, 5722, 5727]
    shortest(graph, route)
    for w in meters:
        assert scores(graph, route, w, 2) == [(6, {})] * 6
        assert scores(graph, route, w, 1)[-1][0] != 6
    print("radius two", ticket[:6])


def bends(graph, ready, absolute, meters):
    examples = {800: (14, 8), 23753: (12, 8), 40352: (11, 7)}
    data = load(HERE / "folds.json.gz")
    assert set(map(int, data)) == set(examples)
    for u, (length, distance) in examples.items():
        panel = data[str(u)]
        assert panel["prep"]["start_lane"] == 0
        h, c, _ = replay(
            graph, ready, absolute, Counter(), Counter(panel["grants"]), panel["prep"]
        )
        for j, label in enumerate(("first", "other")):
            assert panel[label]["start_lane"] == panel["prep"]["end_lane"]
            ts = replay(graph, h, absolute, c, {u ^ j: 1}, panel[label])[2]
            r = path(ts, u ^ j, length)
            if j == 0:
                earlier = r
            else:
                assert r == [v ^ 1 for v in earlier]
            assert r[0] in METHOD["neighbourhood"](graph, r[-1], distance)
            assert r[0] not in METHOD["neighbourhood"](graph, r[-1], distance - 1)
            surviving = []
            sign = 6 - 3 * j
            for i, w in enumerate(meters):
                assert w[r[0]] == sign
                series = scores(graph, r, w, 2)
                if all(val == sign for val, away in series):
                    surviving.append(i)
                    assert any(away for _, away in series)
                    if u == 800 and not j and i == 0:
                        assert series[4][1] == {800: 2, 576: 7}
            assert (
                surviving
                == {
                    800: [0, 5, 7],
                    23753: ([1, 3, 8] if j == 0 else [2, 4, 6]),
                    40352: list(range(9)),
                }[u]
            )
            print(
                "origin",
                r[0],
                "sign",
                sign,
                "to",
                ts[length - 1],
                "distance",
                distance,
                "lifts",
                surviving,
            )


def diameter(graph, w):
    left = set(graph)
    bounds = Counter()
    while left:
        u = left.pop()
        queue = [u]
        for v in queue:
            for x in graph[v]:
                if x in left and w[x] == w[u]:
                    left.remove(x)
                    queue.append(x)
        if not w[u]:
            continue
        for origin in queue:
            dist = {origin: 0}
            todo = deque([origin])
            while todo:
                v = todo.popleft()
                for x in graph[v]:
                    if x in queue and x not in dist:
                        dist[x] = dist[v] + 1
                        todo.append(x)
            bounds[w[u]] = max(bounds[w[u]], max(dist.values()))
    return bounds


def main():
    graph = LAB["levels"]()
    serial = load(LAB["HERE"] / "flights.json.gz")
    ready = LAB["unpack"](serial, "start", "<i")
    q, _ = SOURCE["OLD"]["chart"]()
    meters = [w for a, w in SOURCE["meters"](q)]
    assert len(meters) == 9
    assert all(tuple(x ^ 1 for x in graph[u]) == graph[u ^ 1] for u in graph)
    for w in meters:
        assert all(
            (3 * w[u] - sum(w.get(v, 0) for v in graph[u])) % 9 == 0 for u in graph
        )
    absolute = {}
    ordinary(graph, ready, absolute, meters)
    bends(graph, ready, absolute, meters)
    d = [diameter(graph, w) for w in meters]
    assert all(x[3] == x[6] == 4 and max(x.values()) <= 5 for x in d)
    assert max(d[0].values()) == 4
    # The three meter ratios collapse into two cases under lane exchange.
    w0, w1, w2 = meters[:3]
    assert all(w2[u] == (2 * w1[u] - w0[u]) % 9 == 5 * w1[u ^ 1] % 9 for u in graph)
    for w in meters:
        assert any(
            all(w[u] == k * v[u] % 9 for u in graph)
            for k in (1, 4, 7)
            for v in (w0, w1, w2)
        )
    first = METHOD["explore"](graph, w0, w1, 1)
    assert set(first.values()) == {(110484, 21, 5)}
    second = METHOD["explore"](graph, w0, w1, 2)
    assert second == {
        (1, False): (925928, 32, 8),
        (2, False): (908436, 34, 8),
        (3, False): (814784, 30, 7),
        (1, True): (620264, 25, 6),
        (2, True): (618670, 25, 6),
        (3, True): (606314, 25, 6),
    }
    print("Prefix counts, maximum length and maximum displacement", first, second)


if __name__ == "__main__":
    assert __debug__
    main()
