"""Find opposite paths from actually paid ordinals in one repeat of the 752 books."""

from fractions import Fraction
from heapq import heappop, heappush
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "clock_read.py"))
F, R, P, B = C["F"], C["R"], C["P"], C["B"]
G = 1945


def shortest(edges, source, target):
    dist = {source: 0}
    came = {}
    queue = [(0, source)]
    while queue:
        d, u = heappop(queue)
        if u == target:
            break
        if dist[u] < d:
            continue
        for v, weight in edges[u]:
            if d + weight < dist.get(v, 10**9):
                dist[v] = d + weight
                came[v] = u
                heappush(queue, (d + weight, v))
    assert target in dist
    path = []
    u = target
    while u != source:
        v = came[u]
        path.append((v, u))
        u = v
    path.reverse()
    return dist[target], path


def main():
    raw = C["G"]["load"](HERE / "period.json.gz")
    log, pairs = C["G"]["signed"](raw, False)
    edges = {}
    for u, w in log.items():
        for i in range(len(w)):
            edges[u, i] = [((u, (i + 1) % len(w)), int(i == len(w) - 1))]
    for receipt, issue in pairs.items():
        edges[issue].append((receipt, 0))
    (fc,) = [(F, j) for j, (s, v, _) in enumerate(log[F]) if (s, v) == ("out", R)]
    gs = [(G, j) for j, (s, v, _) in enumerate(log[G]) if (s, v) == ("out", 1950)]
    assert len(gs) == 2
    assert len(log) == 752 and sum(map(len, log.values())) == 2280
    assert [(s, v) for s, v, _ in log[1950]] == [("in", G), ("in", G)]
    assert [(s, v) for s, v, _ in log[F]] == [
        ("in", R),
        ("out", B),
        ("in", B),
        ("in", P),
        ("out", P),
        ("out", R),
    ]
    # Connect each of the four priced transfers across the F period.
    contacts = []
    for u, v in ((F, R), (R, F), (F, B), (B, F)):
        (link,) = [
            (issue, receipt)
            for receipt, issue in pairs.items()
            if issue[0] == u and receipt[0] == v
        ]
        contacts.append(link)
    assert contacts[0][0] == fc
    turns = 0
    for (_, arrive), (leave, _) in zip(
        contacts, contacts[1:] + contacts[:1], strict=True
    ):
        assert arrive[0] == leave[0] and arrive[1] != leave[1]
        turns += int(leave[1] < arrive[1])
    assert turns == 1
    best = None
    for g in gs:
        to, p = shortest(edges, g, fc)
        back, q = shortest(edges, fc, g)
        print(
            g,
            fc,
            "cycles to F and back",
            to,
            back,
            "crossings",
            sum(a[0] != b[0] for a, b in p),
            sum(a[0] != b[0] for a, b in q),
        )
        assert sum(a[0] != b[0] for a, b in p) == sum(a[0] != b[0] for a, b in q) == 366
        assert sum(dict(edges[a])[b] for a, b in p) == to
        assert sum(dict(edges[a])[b] for a, b in q) == back
        if g == gs[0]:
            assert (to, back) == (273, 93)
            assert len([e for e in pairs if e[0] == 1950 and pairs[e] == g]) == 1
        best = min(to + back if best is None else best, to + back)
    assert best == 366
    control = C["G"]["load"](HERE / "early.json.gz")
    chart = C["G"]["R"]["P"]

    def words(u, mode):
        vals = bytes.fromhex(control[mode][str(u)])
        return [
            (chart["peers"](u)[x] if x < 3 else -chart["inputs"](u, False)[x - 3])
            for x in vals
        ]

    sent = words(G, "answer")
    known = words(1950, "answer")
    assert known.count(-G) == sent.count(1950) == 379
    assert known.count(G) == sent.count(-1950) == 1
    ack = known.index(G)
    i = known[:ack].count(-G)
    assert i == 370
    assert known[ack - 1 : ack + 2] == [1949, G, 1947]
    # After removing the three closing issues and their separately matched
    # receipts, every enrolled clock and neighbour agrees with its control.
    assert known[: ack - 1] + known[ack + 2 :] == words(1950, "normal")
    for u in (G, 1949, 1947):
        a, b = words(u, "answer"), words(u, "normal")
        j = len(a) - 1 - a[::-1].index(-1950)
        assert a[:j] + a[j + 1 :] == b
    assert words(1950, "normal").index(1947) == 0
    h = known.index(-1949)
    assert known[:h].count(-G) == 23 and h < ack
    # The next G issue to 1950 in the first repeated block is the 380th.
    first_return = sent.count(1950) + 1
    assert sent.index(-1950) < len(sent) and first_return == 380
    # The replay at 640 openings confirms 370 repeats. Thus the two
    # opposite paid paths fit on the actual books for three source gaps.
    assert best + 3 < 370
    N = 2**21
    assert Fraction(2 * (N + best), N) == Fraction(1048759, 524288)
    last = first_return + 2 * (N + best)
    upper = Fraction(last - i, N)
    assert last == 4195416 and upper == Fraction(2097523, 1048576)
    assert 2280 * (N + best) > 10**9
    print("1950 bounding receipt ordinals", i, last, "upper ratio", upper, float(upper))
    print(
        "k",
        best,
        "chosen N",
        N,
        "total G / N",
        Fraction(2 * (N + best), N),
        2 * (N + best) / N,
    )


if __name__ == "__main__":
    main()
