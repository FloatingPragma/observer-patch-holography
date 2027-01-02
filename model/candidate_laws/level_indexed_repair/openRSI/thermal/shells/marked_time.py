"""Transfer local dates on the modular panel and test two repeated paths."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "modular_source.py"))
P = run_path(str(HERE / "price.py"))
DECODE = P["B"]["P"]["decode"]
NAMED = (19, 40, 3)


def weights(row):
    grants, _, *laps = row
    assert len(laps) == 104
    n = {u: Q(sum(len(r[j]) for _, r in laps), 104) for j, u in enumerate((19, 40))}
    n[3] = M["effective"](n[19], n[40])
    if not any(grants[2:]):
        assert n[3] * 104 == M["C"]["predict"](grants[0])[0][3]
    assert all(96 <= w <= 579 for w in n.values())
    return n


def third(book):
    # Optional extra report by 8, carried on its third issue to 3.
    sent = [i for i, v in enumerate(book[8]) if v == -3][2]
    got = [i for i, v in enumerate(book[3]) if v == 8][2]
    return sent, got, 21 in book[8][:sent]


def stamp(w, edges):
    # Select only a pair of consecutive receipts ending at receipt 28.
    # On this funded prefix 3 must issue between successive intakes.
    if sum(v > 0 for v in w[3][:70]) != 28 or w[3][69] <= 0 or w[3][68] <= 0:
        return None
    assert w[3][70] <= 0  # audit only, two arrivals exhaust the two incoming doors
    latest = {}
    count = 0
    for event in TopologicalSorter(edges).static_order():
        u, k = event
        if u == 40 and w[u][k - 1] > 0:
            count += 1
        latest[event] = (
            count if u == 40 else max((latest[e] for e in edges[event]), default=0)
        )
    return latest[3, 70]


def merged(first, bit):
    graph = TopologicalSorter()
    trie, ends = {}, []
    for trial, (w, raw, edges) in enumerate(first):
        _, got, answer = third(w)
        if bit == "delivered":
            got, answer = 69, stamp(w, edges)
        ids = {}
        for u in NAMED:
            prev, count = -u, 0
            for i, v in enumerate(w[u], 1):
                mark = None
                if u != 3 and v > 0:
                    mark = raw[int(u == 40)][count]
                    count += 1
                if bit and u == 3 and i == got + 1:
                    mark = answer
                prev = ids[u, i] = trie.setdefault((prev, v, mark), len(trie))
            if u != 3:
                assert count == len(raw[int(u == 40)])
            ends.append(prev)
        for e in edges:
            ids.setdefault(e, (trial, e))
        for e, prior in edges.items():
            graph.add(ids[e], *(ids[p] for p in prior))
    # No selected observer's first lap equals or prefixes another one.
    assert len(set(ends)) == len(ends)
    assert set(ends).isdisjoint(p for p, _, _ in trie)
    order = list(graph.static_order())
    assert len(order) >= len(trie)
    assert 4**2 * 96 > 579  # one rank step beats every squared weight ratio
    return len(trie)


def paths(first, n, extra=False):
    for w, raw, _ in first:
        for send, receipt in ((2, 1), (7, 2)):
            assert w[3][send - 1] == -8
            number = w[3][:send].count(-8)
            at = [i for i, v in enumerate(w[8]) if v == 3][number - 1]
            onward = w[8].index(-19, at + 1)
            assert w[8][: onward + 1].count(-19) == receipt
            assert w[19][2 * receipt - 2] == 8
        assert raw[0][:2] == [121, 121]
    assert first[0][0][3][:7] == first[1][0][3][:7]
    assert first[0][0][19][:3] == first[1][0][19][:3]
    a, b = n
    q2 = (a[19] / a[3]) / (b[19] / b[3])
    if extra:
        assert q2 == Q(188, 183)
        assert q2 > (Q(10067, 9933)) ** 2
        return
    assert q2 == Q(117056, 115681)
    tol = Q(2954, 1000000)
    assert q2 > ((1 + tol) / (1 - tol)) ** 2


def check():
    read = M["W"]["R"]["read"]
    panel = read(HERE / "modular_source.json.gz", M["DIGEST"])
    extra = read(HERE / "rate_transfer.json.gz", M["EXTRA"])
    trits = run_path(str(HERE / "three_replies.py"))
    more = read(HERE / "three_replies.json.gz", trits["DIGEST"])
    for rev, (key, *base), (other, *pair) in zip(
        (False, True), panel, extra, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        assert (len(base), len(pair)) == (11, 2)
        first, n = [], []
        for row in base + pair:
            n.append(weights(row))
            words, raw = row[2]
            w = DECODE(words, rev)
            edges, _ = P["graph"](w)
            first.append((w, raw, edges))
        paths(first[9:11], n[9:11])
        assert all(
            a[0][6] == b[0][6] for a, b in zip(pair[0][2:], pair[1][2:], strict=True)
        )
        assert list(M["D"])[6] == 3 and pair[0][0][0] == pair[1][0][0] == 520
        assert n[11][3] / n[12][3] == Q(188, 183)
        assert [third(w) for w, _, _ in first[11:]] == [
            (12, 13 + rev, False),
            (13, 13 + rev, True),
        ]
        original, augmented = merged(first[:11], False), merged(first, True)
        assert (original, augmented) == ((16200, 20337) if rev else (16201, 20340))
        paths(first[11:][::-1], n[11:][::-1], True)
        middle = more[int(rev)][1]
        words, raw = middle[2]
        w = DECODE(words, rev)
        first.append((w, raw, P["graph"](w)[0]))
        assert weights(middle)[3] == Q(4081, 8)
        assert [stamp(w, edges) for w, _, edges in first[-3:]] == [13, 7, 10]
        delivered = merged(first, "delivered")
        assert delivered == (22453 if rev else 22454)
        print(
            "reverse",
            rev,
            "local prefixes",
            original,
            "with report",
            augmented,
            "with mark",
            delivered,
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
