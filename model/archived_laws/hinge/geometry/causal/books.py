"""Only local order and shared entries generate the consensus relation."""

from collections import Counter
from pathlib import Path
import gzip
from hashlib import sha256
import json
import heapq

here = Path(__file__).resolve().parent


ARCHIVE = here.parents[1] / "issued" / "signed_20.json.gz"
SHA = "b3efb4327560bc85510ca506ca1e7c073740f22f8bcc2d1736d9e0156dc6ff7c"


def archive():
    raw = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def load(case):
    assert case in ("H321", "H881")
    raw = archive()
    pages = raw["cases"][case[1:] + "/signed"]["pages"]
    entries = raw["entries"]
    books = [[] for _ in range(20)]
    for ix in pages:
        for a in entries[ix][1]:
            books[a].append(ix)
    return entries, books, SHA


def traverse(entries, books):
    """Merge local cursors. Break ties by author pair, never archive position."""
    position, ordinal = [0] * 20, Counter()
    heads = [None] * 20
    ready = []

    def offer(i):
        if position[i] == len(books[i]):
            heads[i] = None
            return
        ix = books[i][position[i]]
        a, b = sorted(entries[ix][1])
        assert i in (a, b) and a != b
        j = a if i == b else b
        heads[i] = j
        if heads[j] == i:
            assert books[j][position[j]] == ix
            heapq.heappush(ready, (a, b))

    for i in range(len(books)):
        offer(i)
    while ready:
        a, b = heapq.heappop(ready)
        ordinal[a, b] += 1
        yield a, b, ordinal[a, b]
        heads[a] = heads[b] = None
        position[a] += 1
        position[b] += 1
        offer(a)
        offer(b)
    assert position == list(map(len, books))


def extract(case):
    entries, books, h = load(case)
    starts, sizes, blocks = compress(entries, books)
    return starts, sizes, h, blocks


def compress(entries, books):
    # Use each author's last accessible page at every other author to propose
    # the immediate predecessors. verify.audit_chain checks the result afresh.
    clocks = [(0,) * 20] * 20
    last = [None] * 20
    labels, parents, children = [], [], bytearray()
    for k, label in enumerate(traverse(entries, books)):
        labels.append(label)
        a, b, _ = label
        x, y = clocks[a], clocks[b]
        previous = []
        if x[a] > y[a]:
            previous.append(last[a])
        if y[b] > x[b]:
            previous.append(last[b])
        if x[a] == y[a] and x[b] == y[b] and x[a]:
            assert last[a] == last[b]
            previous.append(last[a])
        for p in previous:
            children[p] += 1
        parents.append(tuple(previous))
        children.append(0)
        merged = [max(i, j) for i, j in zip(x, y, strict=True)]
        merged[a] += 1
        merged[b] += 1
        clocks[a] = clocks[b] = tuple(merged)
        last[a] = last[b] = k

    # Join only unbranched consecutive events.
    owner, starts, blocks = [], [], []
    for label, row in zip(labels, parents, strict=True):
        if len(row) == 1 and children[row[0]] == 1:
            j = owner[row[0]]
        else:
            j = len(starts)
            starts.append(sorted({owner[p] for p in row}))
            blocks.append([])
        blocks[j].append(label)
        owner.append(j)
    return starts, list(map(len, blocks)), blocks


def relation(pred):
    n = len(pred)
    past = [0] * n
    future = [0] * n
    cover = []
    for i, row in enumerate(pred):
        for j in row:
            assert j < i
            past[i] |= past[j] | (1 << j)
        for j in row:
            if not any((past[k] >> j) & 1 for k in row):
                cover.append((j, i))
    for a, b in reversed(cover):
        future[a] |= future[b] | (1 << b)
    critical = []
    for x in range(n):
        others = ((1 << n) - 1) ^ ((1 << x) | past[x] | future[x])
        while others:
            y = (others & -others).bit_length() - 1
            others ^= 1 << y
            if not (past[x] & ~past[y] or future[y] & ~future[x]):
                critical.append((x, y))
    return past, cover, critical
