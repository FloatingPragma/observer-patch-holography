"""Find dates on A and B from payments, without a common service counter."""

from collections import defaultdict, deque


DONORS = {1, 37}
FIRST = {4, 17, 26}
SECOND = {30, 19, 10}


def payments(data, words):
    """Match the two ends of each payment by sender, recipient and ordinal."""
    sends = defaultdict(int)
    arrivals = defaultdict(int)
    books = []
    for u, word in enumerate(words):
        events = []
        for b in word:
            c = b & 7
            if c < 3:
                edge = u, data["graph"][u][c]
                counts = sends
            else:
                edge = data["intake"][u][c-3], u
                counts = arrivals
            counts[edge] += 1
            events.append((edge+(counts[edge],), int(c >= 3)))
        books.append(events)
    assert {e: k for e, k in sends.items() if e[1] != data["sink"]} == dict(arrivals)
    return books


def union_order(data, samples, helpers):
    """Merge a transmission if even one of its endpoints needs an identical date."""
    matched = [payments(data, w) for w in samples]
    merged = set()
    for u in range(len(samples[0])):
        if u not in DONORS:
            assert matched[0][u] == matched[1][u]
            cut = 2 if u in helpers else 0
            merged.update(event for event, _ in matched[0][u][cut:])
    dag = defaultdict(set)
    books = []
    for k, entries in enumerate(matched):
        lists = []
        for row in entries:
            indexed = [((e, -1 if e in merged else k), offset) for e, offset in row]
            for i, (x, _) in enumerate(indexed):
                if i:
                    dag[indexed[i-1][0]].add(x)
                dag.setdefault(x, set())
            lists.append(indexed)
        books.append(lists)
    return dag, books


def levels(dag):
    degree = dict.fromkeys(dag, 0)
    rank = dict.fromkeys(dag, 0)
    for targets in dag.values():
        for v in targets:
            degree[v] += 1
    queue = deque(v for v, d in degree.items() if not d)
    while queue:
        v = queue.popleft()
        for u in dag[v]:
            rank[u] = max(rank[u], rank[v]+1)
            degree[u] -= 1
            if not degree[u]:
                queue.append(u)
    if any(degree.values()):
        raise ValueError("The chosen identifications produce a cycle")
    return rank


def calibrate(data, samples, helpers=FIRST, stretch=0):
    """The first two entries at a helper may vary. Every later one is shared."""
    dag, books = union_order(data, samples, helpers)
    rank = levels(dag)
    span = max(rank.values())+1
    if stretch:
        receipts = [e for e, offset in books[0][19] if offset]
        at = rank[receipts[stretch]]
        assert at > 0
        rank = {e: r+span*int(r >= at) for e, r in rank.items()}
        span *= 2
    tables = [[[2*rank[e]+offset for e, offset in row] for row in case] for case in books]
    for i, case in enumerate(tables):
        audit(data, samples[i], case)
    for u, (a, b) in enumerate(zip(*tables, strict=True)):
        if u not in DONORS:
            assert (a != b) == (u in helpers)
            assert a[2:] == b[2:]
    return tables, 2*span


def audit(data, words, dates):
    """Independent check with explicit queues of issue dates."""
    tickets = defaultdict(deque)
    for u, (word, row) in enumerate(zip(words, dates, strict=True)):
        assert all(a < b for a, b in zip(row, row[1:]))
        for byte, time in zip(word, row, strict=True):
            c = byte & 7
            if c < 3:
                v = data["graph"][u][c]
                if v != data["sink"]:
                    tickets[u, v].append(time)
    for v, (word, row) in enumerate(zip(words, dates, strict=True)):
        for byte, time in zip(word, row, strict=True):
            c = byte & 7
            if c >= 3:
                u = data["intake"][v][c-3]
                assert tickets[u, v].popleft()+1 == time
    assert not any(tickets.values())


def apply(u, word, tables, period, bits, helpers=FIRST):
    """One local stream. Only the two donors can choose by their own first symbol."""
    a, b = tables[0][u], tables[1][u]
    assert len(a) == len(b) and len(word) % len(a) == 0
    dates = []
    for i in range(0, len(word), len(a)):
        k = i//len(a)
        if u in DONORS:
            issue = word[i] % 8 < 3
            use_b = issue == (u == 37)
        else:
            use_b = bits[k] if u in helpers else False
        dates.extend(t+k*period for t in (b if use_b else a))
    return dates
