"""Compare three timings of the same one-unit grant on 40's signed book."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INGRESS = run_path(str(HERE / "ingress.py"))
W, T = INGRESS["W"], INGRESS["T"]
ancestors = INGRESS["past"]
D, Replay = W["D"], W["Replay"]
DIGEST = "5cd8d51ca0cce33506359f20b13881e75869760a43326ac814582875230d07d2"
CUTS = range(24, 31)
GROUPS = (25, 27, 29)


def books(r):
    return T["P"]["decode"](r.report()[0], r.rev)


def past(w, j):
    arcs = T["predecessors"](w)
    prefix = Counter(u for u, _ in ancestors(arcs, (23, j)))
    return {u: w[u][: prefix[u]] for u in D}


def bracket(w, end, receipt):
    """Latest predecessor and earliest successor of the grant in each book."""
    edges = T["predecessors"](w)
    future = {p: [] for p in edges}
    for child, parents in edges.items():
        for p in parents:
            future[p].append(child)
    before = ancestors(edges, (40, 12))
    after = ancestors(future, (40, 13))
    for u, bounds in ((19, (4, 15)), (23, (32, end)), (40, (12, 13))):
        assert max(i for v, i in before if v == u) == bounds[0]
        assert min(i for v, i in after if v == u) == bounds[1]
    assert w[40][10:12] == [23, 0] and w[23][31] == -40
    assert (23, 32) in edges[40, 11]
    assert (40, 14 if end >= 41 else 13) in edges[23, end]
    assert w[23][end - 1] == 40
    assert sum(v > 0 for v in w[23][:31]) == 16
    assert sum(v > 0 for v in w[23][:end]) == receipt


def changes(a, b):
    return [i for i, (x, y) in enumerate(zip(a, b, strict=True), 1) if x != y]


def run(o, rev, x, y, cut):
    r = Replay(o, rev, 21, x, 38, y).run(cut)
    prefix = list(map(len, r.words.values()))
    assert prefix[-1] == (11, 12, 12, 12, 12, 12, 13)[cut - 24]
    assert prefix[4] == (32, 33, 34, 35, 36, 38, 40)[cut - 24]
    if prefix[-1] == 12:
        assert r.stock[40] == 0 and D[40][r.hand[40]] == 23
        assert len(r.raw[1]) == 6
    r.stock[40] += 1
    r.run(43 - cut)
    return prefix, r


def join(o, rev):
    """The common suffix starts after operation 43, independently of new surplus."""
    assert all(Replay(o, rev, 21, 33, 38, 36).run(43).full.values())
    base = None
    for cut in range(25, 30):
        _, r = run(o, rev, 33, 36, cut)
        assert all(r.full.values()) and r.peak == {21: 33, 38: 36}
        state = (r.stock, r.hand, r.lane, r.known, list(map(len, r.words.values())))
        if base is None:
            base = state
        assert state == base
        assert list(map(len, r.raw)) == [10, 10]
        assert not run(o, rev, 32, 36, cut)[1].full[21]
        assert not run(o, rev, 33, 35, cut)[1].full[38]


def compare(original, trials):
    rev = original.rev
    before = books(original)
    early, middle, late = [trials[k] for k in GROUPS]
    for k in (25, 27):
        assert trials[k].report() == trials[k + 1].report()
    a, b, c = map(books, (early, middle, late))
    for u in D:
        assert Counter(a[u]) == Counter(b[u]) == Counter(c[u])
        assert changes(a[u], b[u]) == (list(range(36 - rev, 41)) if u == 23 else [])
        assert changes(b[u], c[u]) == {
            38: list(range(67 - rev, 72 - rev)),
            23: list(range(39 - 2 * rev, 44)),
            40: [13, 14],
        }.get(u, [])
    assert early.raw == middle.raw
    assert middle.raw[1] == late.raw[1]
    assert changes(middle.raw[0], late.raw[0]) == [8, 9]
    assert middle.raw[0][7:9] == [128, 128] and late.raw[0][7:9] == [129, 129]
    assert a[40][:12] == b[40][:12] == c[40][:12] == before[40][:12]
    assert b[40][12:14] == [-23, 23] and c[40][12:14] == [23, -23]

    # Compare the full signed past, including books outside 23.
    j = 37 if rev else 39
    assert past(b, j - 1) == past(c, j - 1) == past(before, j - 1)
    assert past(b, j) != past(c, j)
    assert past(c, 40) == past(before, 40)
    assert b[23][j - 1] == 40 and c[23][j - 1] == (38 if rev else -40)
    if not rev:
        assert len(past(b, 38)[40]) == 8
        assert b[23][37:40] == [38, 40, -40]
        assert c[23][37:40] == [38, -40, -10]

    answers = []
    ends = ((35, 18), (37, 19), (41, 21)) if rev else ((36, 19), (39, 21), (42, 22))
    for w, (end, receipt) in zip((a, b, c), ends, strict=True):
        bracket(w, end, receipt)
        pairs = tuple(zip(w[23][31:39], w[23][32:40], strict=True))
        # Even a repeated answer leaves a different pair at every lag.
        assert {
            j - i for i, j in combinations(range(8), 2) if pairs[i] != pairs[j]
        } == set(range(1, 8))
        answers.append(pairs)
    return answers


def check():
    read = W["R"]["read"]
    old = read(HERE / "warning.json.gz", W["DIGEST"])
    data = read(HERE / "external.json.gz", DIGEST)
    assert [row[0] for row in data] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    words = []
    for (key, o, *records), (ref, initial, *controls) in zip(data, old, strict=True):
        rev = key[0]
        assert key == ref and o == initial
        assert [(n, c) for n, c, *_ in records] == list(product((40, 60), CUTS))
        join(o, rev)
        trials = {}
        for n, cut, prefix, signed, raw in records:
            positions, r = run(o, rev, n, n, cut)
            assert positions == prefix and all(r.full.values())
            assert r.finish().report() == (signed, raw)
            W["F"]["audit"](signed, rev, r.local())
            trials[n, cut] = r
        for n in (40, 60):
            reference = Replay(o, rev, 21, n, 38, n).finish()
            assert [[21, n, 38, n], *reference.report()] in controls
            result = compare(reference, {c: trials[n, c] for c in CUTS})
            if n == 40:
                words.extend(result)
            else:
                assert words[-3:] == result
    assert [len(set(w)) for w in words] == [8, 8, 8, 7, 8, 8]
    assert words[3][0] == words[3][6] and words[3][1] != words[3][7]
    assert len(set(map(frozenset, words))) == 6
    print(
        "28 native grants. Three timings at one local position. Six distinct answer sets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
