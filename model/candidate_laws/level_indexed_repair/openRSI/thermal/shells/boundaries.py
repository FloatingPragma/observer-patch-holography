"""Can one date per local prefix work across all eleven splits? BOUNDARIES.md."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SCALE = 10**16


def records(directory):
    fr = run_path(str(directory / "fronts.py"))
    h = fr["H"]
    runs = {}
    for key, *rows in fr["read"]():
        if key[3]:
            continue
        reverse = key[0]
        assert key == [reverse, 0, 0, 0, 113, 118]
        for j, (fund, start, (words, raw), *_) in enumerate(rows):
            assert fund == [3, 104 * j, 10, 104 * (10 - j)] and start == [121, 122]
            books = {}
            for u, word in zip(h["D"], words, strict=True):
                slots = h["S"]["SLOTS"][reverse, u]
                books[u] = [
                    -h["D"][u][k] if k < 3 else slots[k - 3]
                    for k in bytes.fromhex(word)
                ]
            counts = {u: sum(v > 0 for v in row) for u, row in books.items()}
            assert counts == {
                19: 96 + 12 * j,
                8: 288 + 36 * j,
                21: 189 + 9 * j,
                38: 279 - 9 * j,
                23: 648 - 36 * j,
                10: 409 + 17 * j,
                3: 579 - 17 * j,
                40: 216 - 12 * j,
            }
            paid = payments(books)
            # A common end cannot be the last signed posting, or the
            # last receipt, at every station.
            chain = (23, 38, 21, 8, 3, 10)
            for u, v in zip(chain, chain[1:]):
                assert books[u][-2] > 0 and books[u][-1] == -v
                assert books[v][-2] == u and books[v][-1] <= 0
                assert paid[v, len(books[v]) - 1] == (u, len(books[u]))
            # Replay the two relative marks at every delivery. At 8 use
            # the incoming value before any later payment can modify it.
            marks = propagate(books, paid)
            assert [marks[19], marks[40]] == fr["clip"](raw, start)
            assert books[8][:5] == [3, -19, 3, -21, 3]
            assert marks[8][:3] == ([0, 1, 1] if not j else [0, 0, 0])
            runs[reverse, j] = books, counts, paid, raw, marks[8][2]
    assert set(runs) == {(r, j) for r in (False, True) for j in range(11)}
    return runs


def payments(books):
    # Both indices count all postings from 1. Zero denotes collection.
    sent = defaultdict(deque)
    for u, row in books.items():
        for i, v in enumerate(row, 1):
            if v < 0:
                sent[u, -v].append((u, i))
    paid = {}
    for u, row in books.items():
        for i, v in enumerate(row, 1):
            if v > 0:
                paid[u, i] = sent[v, u].popleft()
    assert not any(sent.values())
    return paid


def propagate(books, paid):
    # A working issue takes the two most recent reader marks with it.
    # Earlier than this cut is represented by zero at both readers.
    positions = dict.fromkeys(books, 0)
    known = {u: [0, 0] for u in books}
    issued = {}
    marks = {u: [] for u in (19, 40, 8)}
    left = sum(map(len, books.values()))
    while left:
        before = left
        for u, row in books.items():
            while positions[u] < len(row):
                i = positions[u] + 1
                v = row[i - 1]
                if v > 0:
                    origin = paid[u, i]
                    if origin not in issued:
                        break
                    known[u] = list(map(max, known[u], issued.pop(origin)))
                    if u in (19, 40):
                        known[u][u == 40] += 1
                    if u in marks:
                        marks[u].append(known[u][u != 40])
                elif v < 0:
                    issued[u, i] = tuple(known[u])
                positions[u] = i
                left -= 1
        assert left < before
    assert not issued
    return marks


def exclusion(runs, rev):
    # Four paths, joined by agreement on the two signed prefixes at each switch.
    paths = [
        (
            0,
            [
                (23, 14),
                (23, 16),
                (10, 23 - rev),
                (10, 27 - 3 * rev),
                (3, 15 - 2 * rev),
                (3, 16),
                (8, 5),
            ],
        ),
        (1, [(8, 5), (8, 6), (3, 12 + rev), (3, 16), (10, 14), (10, 16), (23, 9)]),
        (9, [(23, 9), (23, 12), (38, 4 - rev)]),
        (1, [(38, 4 - rev), (38, 5), (23, 14 - rev), (23, 14)]),
    ]
    factors = []
    for pos, (j, path) in enumerate(paths):
        w, n, paid, *_ = runs[rev, j]
        for a, b in zip(path, path[1:]):
            if a[0] == b[0]:
                assert a[1] <= b[1]
            else:
                assert paid[b] == a
        u, i = path[-1]
        other, chain = paths[(pos + 1) % len(paths)]
        assert path[-1] == chain[0]
        assert w[u][:i] == runs[rev, other][0][u][:i] and w[u][i - 1] > 0
        assert sum(y > 0 for y in w[u][:i]) == (3, 5, 3 - rev, 8)[pos]
        factors.append(Q(n[u], n[path[0][0]]))
    assert prod(factors) == Q(12716, 10935) > Q(1078, 1000) ** 2


def components(out):
    # Visit the strongly connected components in causal order.
    back = [[] for _ in out]
    for u, arcs in enumerate(out):
        for v, *_ in arcs:
            back[v].append(u)
    order, todo = [], set()
    for start in range(len(out)):
        stack = [start]
        while stack:
            u = stack.pop()
            if u < 0:
                order.append(~u)
            elif u not in todo:
                todo.add(u)
                stack.append(~u)
                stack.extend(v for v, *_ in out[u])
    for start in reversed(order):
        if start not in todo:
            continue
        group, stack = set(), [start]
        while stack:
            u = stack.pop()
            if u in todo:
                todo.remove(u)
                group.add(u)
                stack.extend(back[u])
        yield group


def dates(out):
    # An arc requires (t_v + z)/sqrt(a) > (t_u + r)/sqrt(b).
    t = [1] * len(out)
    for group in components(out):
        queue = deque(group)
        active = set(group)
        while queue:
            u = queue.popleft()
            active.remove(u)
            for v, a, b, r, z in out[u]:
                needed = isqrt((t[u] + r) ** 2 * a // b) + 1 - z
                if needed > t[v]:
                    assert needed < SCALE
                    t[v] = needed
                    if v in group and v not in active:
                        queue.append(v)
                        active.add(v)
    return t


def fit(runs, extra_bit):
    # Each node is a local prefix across all purchases in this scan,
    # including both priorities. No incoming marks at 8 except the one bit.
    trie, out, ends, continuing = {}, [], {}, set()
    payments_count = 0
    for (_, j), (w, n, paid, raw, bit) in runs.items():
        ids = {}
        for u, row in w.items():
            prev = (u, j if u in (3, 10) else None)  # Private grant at this site.
            receipt = 0
            for i, v in enumerate(row, 1):
                mark = None
                if v > 0:
                    receipt += 1
                    if u in (19, 40):
                        mark = raw[u == 40][receipt - 1]
                    if extra_bit and u == 8 and receipt == 3:
                        mark = bit
                node = trie.setdefault((prev, v, mark), len(trie))
                if node == len(out):
                    out.append(set())
                if i > 1:
                    out[prev].add((node, 1, 1, 0, 0))
                    continuing.add(prev)
                prev = ids[u, i] = node
            assert ends.setdefault(prev, n[u]) == n[u]
        shift = {8: 10000} if not extra_bit and j == 0 else {}
        for (u, i), (v, k) in paid.items():
            out[ids[v, k]].add(
                (ids[u, i], n[u], n[v], shift.get(v, 0), shift.get(u, 0))
            )
        payments_count += len(paid)
    assert not continuing.intersection(ends)
    t = dates(out)
    # Verify each strict relation independently of the construction.
    for u, arcs in enumerate(out):
        assert 0 < t[u] < SCALE
        for v, a, b, r, z in arcs:
            assert (t[u] + r) ** 2 * a < (t[v] + z) ** 2 * b
    # All postings strictly precede every terminal boundary, including
    # in the offset control. Each terminal prefix determines its own count.
    assert (max(t) + 10000) ** 2 < 96 * SCALE**2
    print(
        "extra bit" if extra_bit else "one offset",
        len(t),
        "prefixes,",
        len(ends),
        "endings,",
        payments_count,
        "payments, max ticket",
        max(t),
    )
    assert len(ends) == 153 and payments_count == 59488
    assert len(t) == (108736 if extra_bit else 108731)


def check(directory=HERE):
    runs = records(directory)
    for reverse in (False, True):
        exclusion(runs, reverse)
    print("Both priorities, squared amplification 12716/10935.")
    fit(runs, True)
    fit(runs, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
