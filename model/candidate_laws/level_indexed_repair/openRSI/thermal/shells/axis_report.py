"""Two leading-front inequalities and a direct check inside one book. See AXIS_REPORT.md."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_axis_report.py"))
B = run_path(str(HERE / "pilot_report.py"))
G = B["G"]
X, Y = A["X"], A["Y"]
DIGEST = "52f057f24d83b5ff4baeb58988420b5a47abca68fe8510a0ef06ee4a7c18df7a"
DIRECT = {
    4230: [(26, 28), (25, 29), (25, 28), (25, 28)],
    3633: [(26, 28), (24, 29), (24, 27), (25, 28)],
    1350: [(24, 26), (23, 26), (24, 26), (25, 26)],
}


def arrival(word):
    return next(i for i, k in enumerate(word) if k % 8 >= 3 and k & 128)


def past(graph, book, cuts, u, i):
    """Downward closure through posting i (zero based). No service dates."""
    links, slots, _ = graph
    lengths = {}
    todo = [(u, i + 1)]
    while todo:
        u, n = todo.pop()
        seen = lengths.get(u, 0)
        if seen >= n:
            continue
        lengths[u] = n
        for j in range(seen, n):
            op = book[u][j] % 8
            if op < 3:
                continue
            v = slots[u][op - 3]
            out = links[v].index(u)
            ordinal = sum(w % 8 == op for w in book[u][:j])
            k = [idx for idx, w in enumerate(book[v]) if w % 8 == out][ordinal]
            assert book[v][k] >> 3 == book[u][j] >> 3
            todo.append((v, k + 1))
    return {v: book[v][:k] for v, k in lengths.items()}, sorted(
        (v, k, g) for v, k, g in cuts if k < lengths.get(v, 0)
    )


def local(graph, control, test, h):
    # The original signal is specified by its sender on both copies.
    plain, base = control
    w, cuts = test
    u, v, s = (X, Y, 2730) if h != 1350 else (Y, X, 3249)
    links, slots, rev = graph
    first = B["first"]
    pay = links[s].index(v)
    original = first(w[s], pay, 16)
    assert original == first(plain[s], pay, 16)
    evidence = past(graph, w, cuts, s, original)
    assert evidence == past(graph, plain, base, s, original)
    a = arrival(w[u])
    assert len(evidence[0].get(u, b"")) <= a
    assert past(graph, w, cuts, u, a) == past(graph, plain, base, u, arrival(plain[u]))
    # Show, locally, a second marked receipt after a genuine issue.
    old = 3 + slots[v].index(s)
    assert first(plain[v], old, 16) == arrival(plain[v])
    start = first(w[v], 3 + slots[v].index(u), 16)
    stop = first(w[v], old, 16)
    assert start == arrival(w[v]) and any(k % 8 < 3 for k in w[v][start + 1 : stop])
    assert first(w[u], links[u].index(v), 16) > a
    assert w[v][stop] >> 3 == plain[v][arrival(plain[v])] >> 3
    print(
        "priority",
        rev,
        h,
        "from",
        u,
        "at",
        v,
        "before",
        s,
        "by",
        sum(k % 8 >= 3 for k in w[v][start + 1 : stop + 1]),
        "credits",
    )


def row_test(graph, source, row, original):
    h, j, r, cuts, posts = row
    path = A["ROUTES"][r]
    book = B["unpack"](posts)
    assert len(book) == len(posts)
    rank = B["replay"](graph, source, book, {2893: 1, B["K"]: 216}, cuts)
    k = B["date"](book[B["P"]], graph[2], 16)
    # Reconstruct the grants from local books alone.
    slots = graph[1]
    check = []
    for u, v, n in B["S"]["Z"]["CASES"][j]:
        i = next(i for i, w in enumerate(book[u]) if w % 8 == 3 + slots[u].index(v))
        check.append([u, B["end"](rank, u, i), n])
    if not r:
        assert sorted(check) == sorted(cuts)
        for u in (X, Y):
            i = arrival(original[u])
            assert book[u][: i + 1] == original[u][: i + 1]
        return k, (book, cuts)
    u = path[0]
    i = arrival(book[u])
    assert book[u][: i + 1] == original[u][: arrival(original[u]) + 1]
    check.append([u, B["end"](rank, u, i), 3])
    legs = B["trace"](graph, book, rank, path, 16)
    check.extend([v, B["end"](rank, v, i), 3] for v, i, _ in legs[:-1])
    assert sorted(check) == sorted(cuts)
    dates = [rank[u][i]] + [t for _, _, t in legs]
    breaks = [path[t] for t in range(len(path) - 1) if dates[t + 1] != dates[t] + 1]
    bad = (h, j, r) == (1350, 10, 3)
    assert breaks == ([Y] if bad else [])
    if bad:
        assert dates[2] < dates[1]
    assert k == (dates[-1] + 1) // 2
    return k, (book, cuts)


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "AXIS_REPORT_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = B["data"](A["FILE"], DIGEST)
    active = G["data"](B["Q"]["DELTA"], G["DIGEST"])
    for (rev, graph, sources, _), (flag, rows) in zip(
        B["preparations"](), raw, strict=True
    ):
        assert flag == rev and [row[:3] for row in rows] == [
            [h, *s] for h in A["PANEL"] for s in A["settings"](h)
        ]
        old = {
            (h, t[0]): B["unpack"](t[2])
            for h, _, tests in active[int(rev)][-1]
            for extra, late, t in tests
            if not extra and not late
        }
        readings = {}
        records = {}
        for row in rows:
            h, j, r = row[:3]
            k, book = row_test(graph, sources[h][0], row, old[h, j])
            readings.setdefault((h, j), []).append(k)
            records[h, j, r] = book
        for h in A["PANEL"]:
            for j, (x, y) in zip((4, 6, 8, 10), DIRECT[h], strict=True):
                via = 26 if (h, j) == (1350, 10) else x + 3
                assert readings[h, j] == [None, x, y, via, y - 2]
            if h != 1350:
                _, x, y, via, _ = readings[h, 6]
                _, x8, y8, _, _ = readings[h, 8]
                assert x == x8 and y > y8 and via < y
                local(graph, records[h, 6, 0], records[h, 6, 1], h)
            else:
                _, x, y, _, via = readings[h, 10]
                _, x4, y4, _, _ = readings[h, 4]
                assert y == y4 and x > x4 and via < x
                local(graph, records[h, 10, 0], records[h, 10, 2], h)
        print("reverse", rev, "47 connected reports, one earlier copy")


if __name__ == "__main__":
    check()
