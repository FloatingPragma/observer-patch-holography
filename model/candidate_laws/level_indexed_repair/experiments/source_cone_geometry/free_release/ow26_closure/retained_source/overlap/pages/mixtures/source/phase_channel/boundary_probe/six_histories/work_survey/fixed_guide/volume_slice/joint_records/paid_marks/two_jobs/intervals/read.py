"""Reconstruct the four original causal orders on the same labelled journal endpoints."""

from collections import Counter
from graphlib import TopologicalSorter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOBS = run_path(str(HERE.parent / "run.py"))


def positions(bits):
    while bits:
        first = bits & -bits
        yield first.bit_length() - 1
        bits ^= first


def order(row, panel):
    books = JOBS["J"]["tapes"](row["frames"])
    roster = panel["roster"]
    JOBS["J"]["paired"](books, roster)
    names = []
    for h, book in sorted(books.items()):
        counts = Counter(b % 8 for b in book)
        names.extend((h, op, k) for op in range(6) for k in range(1, counts[op] + 1))
    number = {key: n for n, key in enumerate(names)}
    parents = {n: [] for n in range(len(names))}
    sends, arrivals, clocks, payloads = {}, {}, {}, {}
    for h, book in books.items():
        seen = Counter()
        ticks = clocks[h] = []
        previous = None
        for word in book:
            tag, op = divmod(word, 8)
            seen[op] += 1
            n = number[h, op, seen[op]]
            payloads[n] = tag
            if previous is not None:
                parents[n].append(previous)
            previous = n
            if op < 3:
                v = roster[str(h)]["doors"][op]
                if v is not None:
                    sends[h, v, seen[op]] = n
            else:
                u = roster[str(h)]["incoming"][op - 3]
                assert u is not None
                arrivals[u, h, seen[op]] = n
                ticks.append(n)
    assert sends.keys() == arrivals.keys()
    for ticket, start in sends.items():
        end = arrivals[ticket]
        assert payloads[start] == payloads[end]
        parents[end].append(start)
    topo = list(TopologicalSorter(parents).static_order())
    past, future = [0] * len(topo), [0] * len(topo)
    for n in topo:
        for parent in parents[n]:
            past[n] |= past[parent] | (1 << parent)
    for n in reversed(topo):
        for parent in parents[n]:
            future[parent] |= future[n] | (1 << n)
    return names, payloads, past, future, clocks


def window(result, writer, stop):
    _, _, past, future, clocks = result
    first, last = clocks[writer][0], clocks[writer][stop - 1]
    inside = future[first] & past[last]
    return inside.bit_count(), sum(
        (inside & past[n]).bit_count() for n in positions(inside)
    )


def changed(left, right):
    return {
        (u, v)
        for v, (a, b) in enumerate(zip(left, right, strict=True))
        for u in positions(a ^ b)
    }


def work_at_receipts(tape):
    spent = 0
    counts = []
    for word in tape:
        if word % 8 < 3:
            spent += 1
        else:
            counts.append(spent)
    return counts


def paid_window(panel, keys, mode):
    specimens = [panel["cases"][k][mode] for k in keys]
    start = panel["z"]
    ack = panel["ack"]
    phases = [
        row["frames"] + [row["request"]["first"], row["request"]["pooled"]]
        for row in specimens
    ]
    assert all(len(fs) == 17 for fs in phases)
    for four in zip(*phases, strict=True):
        # Even selecting an individual funded stage, site, door and label
        # leaves no mixed four-input contrast in a complete local count.
        counts = [
            Counter((h, b) for h, words in phase.items() for b in bytes.fromhex(words))
            for phase in four
        ]
        all_keys = set().union(*(set(t) for t in counts))
        assert all(
            counts[0][key] + counts[3][key] == counts[1][key] + counts[2][key]
            for key in all_keys
        )
    books = [JOBS["J"]["tapes"](fs[-2:]) for fs in phases]
    for book in books:
        JOBS["J"]["paired"](book, panel["roster"])
    bits = [[int(k[i]) * int(mode[i] == "E") for i in (0, 1)] for k in keys]
    expected = [int(x + y == 0) for x, y in bits]
    got = [work_at_receipts(book[start])[2] for book in books]
    assert got == expected
    for (x, y), book in zip(bits, books, strict=True):
        words = book[start]
        sent = [v % 8 for v in words if v % 8 < 3]
        assert len(sent) == 1 and panel["roster"][str(start)]["doors"][sent[0]] == ack
        assert len(work_at_receipts(words)) == 3 + x + y
    # All available receiver-local stopping comparisons on these two stages.
    differences = {}
    for h in set.intersection(*(set(b) for b in books)):
        clocks = [work_at_receipts(b[h]) for b in books]
        for ordinal, values in enumerate(zip(*clocks), 1):
            a, b, c, d = values
            if a + d != b + c:
                differences[h, ordinal] = values
    assert differences == ({(start, 3): tuple(expected)} if mode == "EE" else {})
    return expected


def verify(width, panel, mode):
    cases = panel["cases"]
    keys = ("00/11", "01/10", "10/01", "11/00")
    assert set(cases) == set(keys)
    rows = [order(cases[k][mode], panel) for k in keys]
    names, payloads = rows[0][:2]
    assert len(names) == {"3": 2681, "5": 3176}[width]
    assert all(g[0] == names and g[1] == payloads for g in rows)
    p00, p01, p10, p11 = [g[2] for g in rows]
    left = changed(p00, p10)
    right = changed(p00, p01)
    assert [len(left), len(right)] == [9 * int(x == "E") for x in mode]
    assert changed(p01, p11) == left and changed(p10, p11) == right
    ls = {s for pair in left for s in pair}
    rs = {s for pair in right for s in pair}
    assert [len(ls), len(rs)] == [6 * int(x == "E") for x in mode]
    assert ls.isdisjoint(rs)
    for _, _, past, _, _ in rows:
        assert all(
            not (past[u] & (1 << v) or past[v] & (1 << u)) for u, v in product(ls, rs)
        )

    # Two independent windows actually exhibit their one-count contrasts.
    writers = panel["writers"]
    for i, (h, n, volume, base) in enumerate(
        zip(writers, (8, 11), (75, 235), (2262, 21534), strict=True)
    ):
        actual = [window(g, h, n) for g in rows]
        bits = [int(mode[i] == "E") * int(k[i]) for k in keys]
        assert actual == [(volume, base + b) for b in bits]
        # The writer's second donor receipt and the other observer's first
        # receipt from that writer are order-comparable precisely for bit 1.
        recipient = panel["roster"][str(h)]["doors"][0]
        assert recipient % 1_000_000 == (12, 576076)[i]
        incoming = panel["roster"][str(recipient)]["incoming"].index(h)
        recv = names.index((recipient, 3 + incoming, 1))
        w_recv = names.index((h, 3, 2))
        for bit, g in zip(bits, rows, strict=True):
            assert g[4][h][1] == w_recv
            assert bool(g[2][recv] & (1 << w_recv)) == bool(bit)
            assert not (g[2][w_recv] & (1 << recv))
    work = paid_window(panel, keys, mode)
    print(
        width,
        mode,
        len(names),
        "matched endpoints;",
        len(left),
        len(right),
        "changed comparisons; Z payments through receipt 20",
        work,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = JOBS["load"](HERE.parent / "jobs.json.gz")
    assert set(data) == {"3", "5"}
    for width, panel in data.items():
        for mode in JOBS["jobs"]:
            verify(width, panel, mode)
