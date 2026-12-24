"""Two-sided order dimension proof on all 4,061 opening posts."""

from collections import Counter
from heapq import heapify, heappush, heappop

if __package__:
    from .books import archive
else:
    from books import archive

# One linear extension index per critical pair in critical() order.
# The proof checks every pair independently of the search for these assignments.
COLORS = (
    "0022202210330000110220021221131332221232001133311121221202010323003011131330"
    "3331211111122233222002000212213000120201223222001003003003003001112303212222"
    "2221211110323231222002001103303333003031003033003031111122203302213111300122"
    "1113333300012211123013211122321213320221003322301011001123001330021232211313"
    "3211023222201203203303313311222202222000030300000112301220130001313301333211"
    "3031112323223033330011313322011000001133132232221122111133222332223232222220"
    "2011312010303232320301000300011100112221233222322212121223223112322232232232"
    "2230012211311322011000333011100012221222322333232233323113331311333133131322"
    "313311222012130331323011031330030030000111110200111333021131232231200"
)
D = 4
N = 4061
ALL = (1 << N) - 1
LOW = [(11, 15), (5, 20), (7, 20), (9, 18)]
HIGH = [(9, 20), (14, 19), (1, 41), (17, 22)]


def extract(case):
    raw = archive()
    case = raw["cases"][case[1:] + "/signed"]
    assert case["prefix"] == N and raw["n"] == 20
    # Project once to the twenty readable books and discard the archive order.
    books = [[] for _ in range(20)]
    for row in case["pages"][:N]:
        a, b = raw["entries"][row][1]
        assert a != b
        books[a].append((b, row))
        books[b].append((a, row))
    return books


def graph(books):
    # Identify a shared post by the two participants and their local bilateral ordinal.
    local = {}
    touched = {}
    for h, book in enumerate(books):
        bilateral = Counter()
        for k, (g, row) in enumerate(book, 1):
            bilateral[g] += 1
            key = min(h, g), max(h, g), bilateral[g]
            local[h, k] = key
            match, receipts = touched.setdefault(key, (row, {}))
            assert match == row and h not in receipts
            receipts[h] = k
    assert len(touched) == N
    labels = sorted(touched)
    lookup = {key: v for v, key in enumerate(labels)}
    ids = {k: lookup[v] for k, v in local.items()}
    edges = [set() for _ in labels]
    for h, book in enumerate(books):
        for k in range(1, len(book)):
            edges[ids[h, k]].add(ids[h, k + 1])
    info = []
    for a, b, k in labels:
        _, pages = touched[a, b, k]
        assert set(pages) == {a, b}
        info.append([a, b, k, pages[a], pages[b]])
    witness = [ids[x] for x in LOW + HIGH]
    return edges, info, witness


def linear(edges):
    indegrees = [0] * N
    for nexts in edges:
        for v in nexts:
            indegrees[v] += 1
    ready = [v for v, n in enumerate(indegrees) if not n]
    heapify(ready)
    ordered = []
    while ready:
        x = heappop(ready)
        ordered.append(x)
        for y in edges[x]:
            indegrees[y] -= 1
            if not indegrees[y]:
                heappush(ready, y)
    assert len(ordered) == N
    return ordered


def cones(edges):
    before, after = [0] * N, [0] * N
    seq = linear(edges)
    for x in seq:
        for y in edges[x]:
            before[y] |= before[x] | (1 << x)
    for x in reversed(seq):
        for y in edges[x]:
            after[x] |= after[y] | (1 << y)
    return before, after


def bits(x):
    while x:
        v = x & -x
        yield v.bit_length() - 1
        x -= v


def critical(edges, before, after):
    # Only for finding a candidate. The independent check avoids this reduction.
    parents = [set() for _ in edges]
    for a, nexts in enumerate(edges):
        for b in nexts:
            parents[b].add(a)
    pairs = []
    for a in range(N):
        extra = ALL ^ (before[a] | after[a] | 1 << a)
        for v in parents[a]:
            extra &= after[v]
        for b in bits(extra):
            if all(after[a] & (1 << k) for k in edges[b]):
                pairs.append((a, b))
    return pairs


def realize(case="H321"):
    edges, labels, witness = graph(extract(case))
    pairs = critical(edges, *cones(edges))
    assert len(pairs) == len(COLORS)
    ranks = [[] for _ in edges]
    for k in range(D):
        extra = [x.copy() for x in edges]
        for (a, b), color in zip(pairs, COLORS, strict=True):
            if int(color) == k:
                extra[b].add(a)
        for i, v in enumerate(linear(extra), 1):
            ranks[v].append(i)
    verify(edges, witness, ranks)
    return labels, ranks


def verify(edges, witness, ranks):
    before, _ = cones(edges)
    assert len(ranks) == N and all(len(t) == D for t in ranks)
    # A direct all-pairs check, independent of how the orders were found.
    smaller = [ALL] * N
    for k in range(D):
        assert sorted(row[k] for row in ranks) == list(range(1, N + 1))
        prefix = 0
        for v in sorted(range(N), key=lambda v: ranks[v][k]):
            smaller[v] &= prefix
            prefix |= 1 << v
    assert smaller == before
    assert len(set(witness)) == 2 * D
    for i, x in enumerate(witness):
        row = [int(bool(before[y] & (1 << x))) for y in witness]
        assert row == [int(i < D <= j and i != j - D) for j in range(2 * D)]
