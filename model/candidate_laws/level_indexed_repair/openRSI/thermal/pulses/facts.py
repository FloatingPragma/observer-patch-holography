"""Which predictions pass to both receivers before the probes are over?"""

from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("single.py")))
N = 2080


def traces():
    columns = []
    for v in (38, 21):
        edges, _, _ = M["graph"](v)
        col = []
        for i in range(N):
            j = i
            out = bytearray()
            for u in M["TRAIN"]:
                j, w = edges[u][j]
                out.extend(w)
            assert i == j and len(out) == M["LENGTH"][v]
            col.append(bytes(out))
        columns.append(col)
    return list(zip(*columns, strict=True))


def frontier(records):
    # A second word can collide only within a tie in the first.
    # A longest common prefix in each such group occurs on adjacent words.
    pairs = sorted(records, key=lambda row: row[1])
    assert len({y for _, y in pairs}) == len(pairs)
    result = []
    last = 1000
    for i in range(M["READ"][38] + 1):
        k = 0
        prev = {}
        for x, y in pairs:
            key = x[:i]
            if key in prev:
                before = prev[key]
                if y[:k] == before[:k]:
                    while y[k] == before[k]:
                        k += 1
                    k += 1
            prev[key] = y
        assert k <= last
        if k < last:
            result.append((i, k))
            last = k
    return result


def profile(records, i, k):
    edges = {(x[:i], y[:k]) for x, y in records}
    left = {x: a for a, x in enumerate(sorted({x for x, y in edges}))}
    right = {y: b + len(left) for b, y in enumerate(sorted({y for x, y in edges}))}
    roots = list(range(len(left) + len(right)))

    def root(n):
        while n != roots[n]:
            roots[n] = roots[roots[n]]
            n = roots[n]
        return n

    cycles = 0
    for x, y in edges:
        a, b = root(left[x]), root(right[y])
        if a == b:
            cycles += 1
        else:
            roots[a] = b
    comp = len({root(n) for n in range(len(roots))})
    assert cycles == len(edges) - len(roots) + comp
    return len(edges), len(left), len(right), comp, cycles


def cycle(records, i, k):
    # mixed prefix graph
    left = {}
    right = {}
    for idx, (x, y) in enumerate(records):
        left.setdefault(x[:i], set()).add(idx)
        right.setdefault(y[:k], set()).add(idx)
    pool = set(range(len(records)))
    while True:
        drop = set()
        for group in [*left.values(), *right.values()]:
            cut = group & pool
            if len(cut) == 1:
                drop.update(cut)
        if not drop:
            return sorted(pool)
        pool -= drop


def check():
    records = traces()
    assert len(records) == len(set(records)) == N
    assert frontier(records) == [(0, 197), (138, 132), (144, 79), (209, 0)]
    for i, k, edges, left, right, shared, cycles in [
        (17, 17, 417, 119, 90, 1, 209),
        (18, 18, 492, 148, 112, 4, 236),
        (137, 137, 2079, 2046, 2027, 1994, 0),
        (138, 132, 2080, 2050, 2007, 1977, 0),
        (138, 138, 2080, 2050, 2027, 1997, 0),
        (144, 79, 2080, 2059, 1575, 1555, 1),
        (145, 79, 2080, 2062, 1575, 1557, 0),
        (209, 197, 2080, 2080, 2080, 2080, 0),
    ]:
        assert profile(records, i, k) == (edges, left, right, shared, cycles)
    # At fixed 144, a cycle survives through 101. From 102 onward
    # splitting vertices in a forest cannot produce a cycle.
    assert profile(records, 144, 101)[-1] == 1
    assert profile(records, 144, 102)[-1] == 0
    cells = cycle(records, 144, 79)
    assert len(cells) == 4
    square = []
    for a, b in [(9, 13), (29, 0), (31, 1), (8, 48)]:
        views = []
        for v in (38, 21):
            edges, _, _ = M["graph"](v)
            i = 0
            for u in (3,) * a + (10,) * b:
                i = edges[u][i][0]
            views.append(i)
        assert views[0] == views[1]
        square.append(views[0])
    assert sorted(square) == cells
    x, y = zip(*(records[i] for i in square), strict=True)
    assert x[0][:144] == x[3][:144] != x[1][:144] == x[2][:144]
    assert y[0][:101] == y[2][:101] and y[1][:101] == y[3][:101]
    assert y[0][:79] != y[1][:79]
    assert [r[144] for r in x] == [1, 0, 1, 0]
    assert [r[101] for r in y] == [1, 0, 0, 1]
    print("Minimum joint prefixes", frontier(records))
    print("At 144 and 79 one ambiguous square. Read 145 at 38 or 102 at 21.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
