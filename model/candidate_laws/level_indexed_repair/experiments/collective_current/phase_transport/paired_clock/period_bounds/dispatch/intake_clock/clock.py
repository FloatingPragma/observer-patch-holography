"""Recover gaps between payable intakes, then test proposed observer durations."""
from collections import defaultdict
from functools import cache
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MEM = run_path(str(HERE.parent / "memory.py"))
LAB, R = MEM["LAB"], MEM["R"]
A, B, C, Y, Z, U, V = (R[k] for k in "ABCYZUV")
READERS = (Y, Z, U, V)
NORMAL = ((6, 2), (3, 3))
REVERSED = ((6, 1), (5, 2))
WHOLE = ((6, 2), (2, 4))
DIGEST = "6c8999447763dc1e135af6a70a85050dede608df1de891cf4b57110c2bc26f7e"


def offsets(nodes, edges):
    """Exact witness for z[y] >= z[x] + w. A positive cycle fails."""
    z = dict.fromkeys(nodes, 0)
    for _ in range(len(z)):
        for (x, y), w in edges.items():
            z[y] = max(z[y], z[x] + w)
    assert all(z[y] >= z[x] + w for (x, y), w in edges.items())
    return z


def ordinals(books, sent):
    """Within a connected component every signed path gives the same difference."""
    block = {}
    graph = defaultdict(list)
    for x, word in books.items():
        assert 0 < len(word) <= 144
        block[x] = LAB["groups"](word)
        previous = None
        for issue, run in groupby(word, lambda op: op < 3):
            items = tuple(run)
            assert 1 <= len(items) <= 3 and len(set(items)) == len(items)
            if issue and previous is not None:
                assert len(items) == previous
            previous = len(items)
        for i in range(block[x][-1]+1):
            graph[x, i] = []
    for (x, i), (y, j) in sent.items():
        a, b = (x, block[x][i]), (y, block[y][j])
        graph[a].append((b, 1))
        graph[b].append((a, -1))

    component, value = {}, {}
    for start in graph:
        if start in value:
            continue
        component[start] = start
        # The two sides of the local contact graph have opposite parity.
        value[start] = sum(start[0]) % 3
        todo = [start]
        while todo:
            u = todo.pop()
            for v, step in graph[u]:
                target = value[u] + step
                if v not in value:
                    value[v], component[v] = target, start
                    todo.append(v)
                assert value[v] == target
    assert all(value[x, i] % 2 == sum(x) % 3 for x, i in graph)

    # Distinct components can have unmeasured relative offsets. Verify
    # at least one completion. Paid-edge inequalities are independent of it.
    links = {}
    certain = set()
    for x, row in block.items():
        if len({component[x, i] for i in row}) == 1:
            certain.add(x)
        for i in range(row[-1]):
            a, b = (x, i), (x, i+1)
            pair = component[a], component[b]
            gap = 2 + value[a] - value[b]
            links[pair] = max(links.get(pair, gap), gap)
    move = offsets(component.values(), links)
    assert all(k % 2 == 0 for k in move.values())
    g = {u: value[u] + move[component[u]] for u in graph}
    return {x: [g[x, i] for i in row] for x, row in block.items()}, certain


def reports(books, sent, pairs):
    """Check that no registered stamp adds a missing inherited order."""
    incoming = {target: source for source, target in sent.items()}

    @cache
    def latest(x, i, author):
        if not i:
            return 0
        if x == author:
            return sum(op >= 3 for op in books[x][:i])
        previous = latest(x, i-1, author)
        if (x, i) in incoming:
            return max(previous, latest(*incoming[x, i], author))
        return previous

    for x, y, marks in pairs:
        for reader, author, row in ((x, y, marks[0]), (y, x, marks[1])):
            assert row == [latest(reader, i, author)
                           for i, op in enumerate(books[reader], 1) if op >= 3]


def prices(books, ranks, sent, g, lines):
    # Each transfer needs 2(origin[y]-origin[x]) > a + b*t - p.
    terms = defaultdict(set)
    for (x, i), (y, j) in sent.items():
        r, k = ranks[x, i]
        s, zero = ranks[y, j]
        assert 1 <= k <= 3 and zero == 0 and g[y][j] == g[x][i]+1
        terms[x, y].add((2*k, 1 + 2*(r-s)))

    # Opposite payments give both claimed lower bounds, without origins.
    necessary = {((a+c)//2, (b+d)//2) for (x, y), forward in terms.items()
                 for a, b in forward for c, d in terms[y, x]}
    assert set(lines) <= necessary
    (u, v), (w, z) = lines
    assert u > w and v < z
    # Weak offset solutions at t=0, the intersection and the final ray.
    # Every larger p makes every transfer strict.
    for unit, t, p in ((1, 0, u), (z-v, u-w, u*(z-v) + v*(u-w)), (0, 1, z)):
        edges = {pair: max(a*unit + b*t - p for a, b in row)
                 for pair, row in terms.items()}
        offsets(books, edges)

    # One explicit transfer without per-reader offsets. p=8, t=1/3.
    # Multiply every date by 6 and check all operations and payments.
    dates = {(x, i): 23*g[x][i] + 2*r + 6*k for (x, i), (r, k) in ranks.items()}
    assert all(dates[x, i] < dates[x, i+1] for x in books for i in range(1, len(books[x])))
    assert all(dates[src] < dates[dst] for src, dst in sent.items())
    assert all(b <= (7 if a == 2 else 5) for row in terms.values() for a, b in row)
    return max(b for row in terms.values() for a, b in row if a == 6)


def example(ranks, sent, g):
    for x, i, y, j in ((U, 4, V, 1), (V, 3, A, 4), (A, 5, V, 5), (V, 6, U, 6)):
        assert sent[x, i] == (y, j)
    for x, i, j in ((V, 1, 3), (A, 4, 5), (V, 5, 6)):
        assert g[x][i] == g[x][j]
    assert g[U][6] - g[U][4] == 4
    assert ranks[U, 5][1] and ranks[U, 6][1] == 0
    # Two pairs of opposite transfers, in operation numbers.
    for x, i, y, j, r, k, s in (
        (Y, 16, A, 13, 8, 3, 7), (A, 18, Y, 17, 9, 3, 9),
        (U, 4, V, 1, 2, 1, 1), (V, 18, U, 16, 9, 2, 8),
    ):
        assert sent[x, i] == (y, j) and ranks[x, i] == (r, k) and ranks[y, j] == (s, 0)


def contrasts(ranks, sent, illustrate):
    """Compare issue-to-receipt spans within each directed contact."""
    def tickets(a, b):
        row = {}
        for (x, i), (y, j) in sent.items():
            if (x, y) == (a, b) and i > 120:
                r, k = ranks[x, i]
                assert j > 120
                row[i, j] = k, r - ranks[y, j][0]
        assert len(row) == 4
        return row

    vu, zy, yz = tickets(V, U), tickets(Z, Y), tickets(Y, Z)
    assert set(vu.values()) == {(1, 0), (1, 1), (2, 0), (2, 1)}
    assert {(1, -2), (2, -2)} <= set(zy.values())
    assert set(yz.values()) == {(1, 1), (1, 2)}
    if illustrate:
        assert vu == {(126, 126): (1, 0), (133, 132): (1, 1),
                      (144, 144): (2, 0), (138, 136): (2, 1)}
        assert zy[126, 126] == (1, -2) and zy[139, 140] == (2, -2)
        assert yz[144, 143] == (1, 1) and yz[138, 135] == (1, 2)


def verify(books, pairs, lines, illustrate=False):
    ranks, sent = LAB["LEDGER"](books)
    g, certain = ordinals(books, sent)
    reports(books, sent, pairs)
    worst = prices(books, ranks, sent, g, lines)
    assert set(READERS) <= certain
    if illustrate:
        example(ranks, sent, g)
    if len(books[V]) == 144:
        contrasts(ranks, sent, illustrate)
    if lines != WHOLE:
        assert len(certain) == 79
        for x in READERS:
            for i in range(1, len(books[x])-23):
                j = i + 24
                r, k = ranks[x, i]
                assert ranks[x, j] == (r+12, k)
                assert g[x][j] - g[x][i] == 16
                starts = LAB["groups"](books[x][i-1:j])[-1]
                assert starts == (8 if x in (Y, Z) else 7)
    else:
        # Two Level 5 spans of the same length in operations differ by one issue unit.
        for i, extra in ((1, 0), (19, 1)):
            r, k = ranks[Y, i]
            assert ranks[Y, i+24] == (r+12, k+extra) and g[Y][i+24] - g[Y][i] == 16
    return len(sent), worst


def check():
    total = 0
    records = MEM["read"](LAB["FILE"], DIGEST)
    assert [q for q, _ in records] == [19, 22, 25, 28]
    for q, row in records:
        books, marks = R["decode"](row)
        count, worst = verify(books, [(Z, Y, marks)], NORMAL, illustrate=q == 28)
        assert (count, worst) == (5328, 5)
        total += count

    controls = MEM["read"](R["FILE"], R["DIGEST"])
    for key, row in controls:
        books, marks = R["decode"](row)
        if len(key) == 3:
            count, _ = verify(books, [(U, B, marks)], NORMAL)
        else:
            level, desc = key
            lines = WHOLE if level == 5 else NORMAL if desc else REVERSED
            pairs = [(x, B, m) for x, m in zip((A, C, U), marks, strict=True)]
            count, _ = verify(books, pairs, lines)
        assert count == (4018 if key[0] == 5 else 4440)
    return total, len(controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    count, controls = check()
    print(count, "internal payments across four panels.", controls, "archived controls.")
