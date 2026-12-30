"""Bound a common lower transit time from the enrolled payments alone."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
m = run_path(str(HERE / "read.py"))
F, R, P, FAR, TRAIN, load = (m[k] for k in ("F", "R", "P", "FAR", "TRAIN", "load"))
UNIT = 10**12


def ordered(words, prices):
    """Return the causal DAG with integer lower and upper work lengths."""
    links = defaultdict(list)
    events = []
    for u, w in words.items():
        for j, d in enumerate(w):
            node = len(events)
            events.append((u, j))
            if j:
                links[node - 1].append((node, 0))
        assert len(w)
    index = {ev: i for i, ev in enumerate(events)}
    for u, w in words.items():
        for v in sorted(set(w).intersection(words)):
            price = prices[u, v]
            assert price == prices[v, u]
            a, b = (x * UNIT for x in m["root"](price))
            assert int(a) == a and b == a + 1
            tx = [index[u, j] for j, d in enumerate(w) if d == v]
            rx = [index[v, j] for j, d in enumerate(words[v]) if d == -u]
            for i, j in zip(tx, rx, strict=True):
                links[i].append((j, int(a)))
    counts = [0] * len(events)
    for targets in links.values():
        for j, _ in targets:
            counts[j] += 1
    work = deque(i for i, c in enumerate(counts) if c == 0)
    topo = []
    while work:
        i = work.popleft()
        topo.append(i)
        for j, _ in links[i]:
            counts[j] -= 1
            if not counts[j]:
                work.append(j)
    assert len(topo) == len(events)
    return events, links, topo


def panel(words, graph, scope, upper, clock, interval=None):
    events, links, topo = graph
    ticks = {}
    body = []
    h, payer = clock
    for i in topo:
        u, n = events[i]
        if u == h and words[u][n] == -payer:
            ticks[i] = len(ticks) + 1
        out = []
        for j, a in links[i]:
            pair = {u, events[j][0]}
            price = scope == "all" or (scope == "star" and F in pair) or pair == {F, R}
            out.append((j, a + int(upper) if price and a else 0))
        t = ticks.get(i)
        body.append((i, t if interval is None or t in interval else None, out))
    assert len(ticks) >= 10
    return body


def limit(body):
    """Largest feasible conversion for weak inequalities with these rounded lengths."""
    # Start with a trial scale. At a violated pin, replay a path giving
    # a new upper bound. A pass without violations certifies feasibility.
    g = Q(20)
    witness = None
    while True:
        a, b = g.numerator, g.denominator * UNIT
        labels = [None] * len(body)
        prev = [None] * len(body)
        best = 0
        for i, tick, links in body:
            if tick:
                date = b * tick
                if labels[i] is not None and labels[i] - date > best:
                    best = labels[i] - date
                    end = i, tick, prev[i]
                labels[i] = date
                prev[i] = None
            if labels[i] is None:
                continue
            for j, length in links:
                t = labels[i] + a * length
                if labels[j] is None or t > labels[j]:
                    labels[j] = t
                    prev[j] = (i, length)
        if not best:
            assert witness is not None
            return g, witness
        j, stop, last = end
        prev[j] = last
        path = []
        while prev[j] is not None:
            i, length = prev[j]
            path.append((i, j, length))
            j = i
        start, rem = divmod(labels[j], b)
        assert rem == 0 and start < stop
        new = Q(UNIT * (stop - start), sum(n for _, _, n in path))
        assert new < g
        g = new
        witness = (start, stop, list(reversed(path)))


def check(rec, old):
    chart = {int(u): v for u, v in rec["chart"].items()}
    sites = tuple(map(int, old["chart"]))
    assert len(sites) == 17
    for u in old["chart"]:
        assert old["chart"][u] == rec["chart"][u]
        for book, tapes in old["cuts"].items():
            if book.endswith("/48"):
                continue
            assert tapes[u] == rec["books"][book][u]
    prices = FAR["WORK"]["table"](rec, sites, chart, -1, 96)
    assert prices[F, R] == Q(193, 288)
    words = FAR["directions"](FAR["decode"](old, old["cuts"]["zero"]))
    graph = ordered(words, prices)
    events = graph[0]
    result = []
    for label, scope, window in [
        ("short", "all", (8, 10)),
        ("early", "all", range(1, 21)),
        ("pair", "pair", None),
        ("star", "star", None),
        ("all", "all", None),
    ]:
        (hi, proof), (lo, _) = [
            limit(panel(words, graph, scope, up, (F, P), window))
            for up in (False, True)
        ]
        assert 0 < lo <= hi < 20 and hi - lo < Q(1, 10**11)
        start, stop, path = proof
        moves = [
            (events[i], events[j], str(prices[events[i][0], events[j][0]]))
            for i, j, n in path
            if n
        ]
        assert all(
            events[i][0] == events[j][0]
            or words[events[i][0]][events[i][1]] == events[j][0]
            for i, j, _ in path
        )
        if label == "early":
            assert stop == start + 1
            assert [(a[0], b[0]) for a, b, _ in moves] == [
                (F, R),
                (R, F),
                (F, 62832),
                (62832, F),
                (F, P),
                (P, F),
            ]
            assert sum(n for _, _, n in path) > Q(24, 5) * UNIT
            assert hi < Q(203948, 1000000)
        if label == "all" and hi < Q(61222, 10**6):
            assert len(moves) == 20 and stop == start + 1
            assert sum(n for _, _, n in path) > 16 * UNIT
            assert all(
                b[0] == c[0] and b[1] < c[1]
                for (_, b, _), (c, _, _) in zip(moves, moves[1:])
            )
        if label == "short":
            assert (start, stop, len(moves)) == (8, 10, 8) and hi < Q(306, 1000)
        if label == "pair":
            assert len(moves) == 3 and hi < Q(407190, 1000000)
        assert any(events[i][0] == events[j][0] for i, j, _ in path)
        result.append((label, lo, hi, start, stop, moves))
    return result


def main():
    cases = load(TRAIN / "on_ticket/survey.json.gz")
    records = load(HERE / "contacts.json.gz")
    assert (
        set(records) == {k for k in cases if k.endswith("/period")}
        and len(records) == 12
    )
    ranges = defaultdict(list)
    for key, rec in records.items():
        for arm in ("plain", "prompt"):
            other = cases[key.replace("period", arm)]
            assert other["chart"] == cases[key]["chart"]
            assert FAR["strip"](other["cuts"]["zero"]) == FAR["strip"](
                cases[key]["cuts"]["zero"]
            )
        for label, lo, hi, start, stop, moves in check(rec, cases[key]):
            if label == "all":
                assert hi < (
                    Q(61222, 10**6) if key.startswith("0/") else Q(76547, 10**6)
                )
            ranges[label].append((lo, hi))
            if key == "0/2/three/period":
                print(label, start, stop, "one-based issue and receipt ordinals")
                print(
                    " ".join(f"{u}.{i + 1}>{v}.{j + 1}" for (u, i), (v, j), _ in moves)
                )
    for label, pairs in ranges.items():
        print(
            label,
            len(pairs),
            float(min(a for a, _ in pairs)),
            float(max(b for _, b in pairs)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
