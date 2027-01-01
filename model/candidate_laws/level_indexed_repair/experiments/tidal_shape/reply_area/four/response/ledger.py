"""Audit clearance separately from reading the last doors on the four books."""

from collections import Counter


def clearance(row, books, q):
    """Check all seven books and locate busy entrances. No lane enters a price."""
    sites = row["sites"]
    tape = [bytes.fromhex(w) for w in books]
    assert len(tape) == len(sites) == 7
    ptr = [0] * 7
    extra = [row["funds"], 0, 0, *q]
    ready = row["first"][:]
    entrances, overlaps = [], []
    lost = lane = idle = 0
    while any(extra):
        busy = any(extra[3:])
        arrived = [[] for _ in sites]
        idle += 1
        for i, u in enumerate(sites):
            if u % 2 != lane:
                continue
            for _ in range(min(extra[i], 3)):
                idle = 0
                d = tape[i][ptr[i]]
                assert d == ready[i]
                ready[i] = (d + 1) % 3
                ptr[i] += 1
                extra[i] -= 1
                v = row["doors"][i][d]
                if v == row["sink"]:
                    lost += 1
                    continue
                assert v % 2 != lane
                j = sites.index(v)
                arrived[j].append(3 + row["inlets"][j].index(u))
                if (i, j) == (2, 3):
                    entrances.append(tuple((k - 1) % 3 for k in ready[3:]))
                    if busy:
                        overlaps.append(len(entrances))
        for j, slots in enumerate(arrived):
            for x in sorted(slots):
                assert tape[j][ptr[j]] == x
                extra[j] += 1
                ptr[j] += 1
        assert idle < 2
        lane = 1 - lane
    assert lost == row["funds"] + sum(q)
    assert ptr == list(map(len, tape))
    return entrances, overlaps


def report(row, books):
    """Infer four prefixes by matching internal issues and receipts at each cut."""
    group = row["sites"][-4:]

    def local(v):
        if v in group:
            return group.index(v)
        return -1 if v == row["sites"][2] else 4

    doors = [[local(v) for v in ds] for ds in row["doors"][-4:]]
    sent, arrived, counts = [], [], []
    for i, raw in enumerate(books[-4:]):
        w = bytes.fromhex(raw)
        paid = [d for d in w if d < 3]
        received = [local(row["inlets"][i - 4][d - 3]) for d in w if d >= 3]
        sent.append(paid)
        arrived.append(received)
        totals = [[0] * 4]
        for d in paid:
            new = totals[-1][:]
            j = doors[i][d]
            if j in range(4):
                new[j] += 1
            totals.append(new)
        counts.append(totals)

    # Each reader keeps one unit at settlement. Use complete books for the
    # retrospective cut, without a grant label or the opening hands.
    net = [len(a) - len(b) for a, b in zip(sent, arrived)]
    assert min(net) >= 0
    work = net[:]
    states, paid_at = [], []
    for m in range(191):
        while True:
            out = [counts[i][work[i]] for i in range(4)]
            nxt = [net[j] + sum(t) for j, t in enumerate(zip(*out))]
            nxt[0] += m
            if nxt == work:
                break
            assert all(x <= y for x, y in zip(work, nxt))
            work = nxt
        if m < 81:
            continue
        for i in range(4):
            n = work[i] - net[i]
            expected = Counter({j: v[i] for j, v in enumerate(out) if v[i]})
            if i == 0:
                expected[-1] = m
                assert arrived[i][n] == -1
            assert Counter(arrived[i][:n]) == expected
        assert min(work) > 0
        states.append(tuple(sent[i][v - 1] for i, v in enumerate(work)))
        paid_at.append(tuple(work))
    return doors, states, paid_at
