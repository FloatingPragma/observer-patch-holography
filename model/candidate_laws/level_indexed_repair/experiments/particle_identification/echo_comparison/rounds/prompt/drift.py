"""Bound the change in receipts per prompt round from the nine local books."""
from collections import Counter, defaultdict

# Number of gaps per window, early credits, early rounds, late credits, late floor.
WINDOWS = {
    132: (204, 387, 208, 218, 605),
    144: (262, 618, 265, 285, 503),
    146: (215, 409, 219, 233, 571),
    148: (255, 622, 255, 275, 515),
    151: (247, 552, 249, 262, 522),
    157: (224, 462, 228, 235, 570),
    158: (237, 560, 238, 253, 541),
    781: (177, 246, 192, 184, 612),
    782: (230, 434, 234, 243, 529),
}


def pieces(books):
    """Signed path lengths. Skip payments with no previous intake at the sender."""
    steps = defaultdict(list)
    for (a, b), launches in books.sent.items():
        if b not in books.end:
            continue
        arrivals = books.received[a, b]
        assert len(launches) == len(arrivals) and (b-a) % 2
        for i, j in zip(launches, arrivals):
            if i:
                steps[a, i].append(((b, j), 1))
                steps[b, j].append(((a, i), -1))
    root, phase = {}, {}
    for u, ends in books.end.items():
        for i in range(1, len(ends)):
            start = u, i
            if start in root:
                continue
            root[start], phase[start] = start, 0
            stack = [start]
            while stack:
                a = stack.pop()
                for b, delta in steps[a]:
                    if b in root:
                        assert root[b] == start and phase[b] == phase[a]+delta
                    else:
                        root[b], phase[b] = start, phase[a]+delta
                        stack.append(b)
    return root, phase


def lower_bounds(graph, start):
    """Each path weight is a lower bound. Stop at stable labels or reject a positive cycle."""
    bounds = {start: 0}
    pending = {start}
    for _ in range(len(graph)+1):
        fresh = set()
        for a in pending:
            for b, cost in graph[a].items():
                candidate = bounds[a]+cost
                if b not in bounds or bounds[b] < candidate:
                    bounds[b] = candidate
                    fresh.add(b)
        if not fresh:
            return bounds
        pending = fresh
    raise AssertionError("Inconsistent local orders")


def audit(books):
    root, phase = pieces(books)
    graph = {r: {} for r in set(root.values())}
    gaps = Counter()
    for u, ends in books.end.items():
        for i in range(1, len(ends)-1):
            a, b = (u, i), (u, i+1)
            if u == 146 and root[a] == root[b]:
                gaps[phase[b]-phase[a]] += 1
            # One round or more between successive intakes at one reader.
            row, key = graph[root[a]], root[b]
            value = 2+phase[a]-phase[b]
            if key not in row or row[key] < value:
                row[key] = value
    assert gaps == {2: 531, 4: 83, 6: 17}
    # Reach every piece from an artificial lower bound to check global feasibility.
    lower_bounds({**graph, None: dict.fromkeys(graph, 0)}, None)
    assert set(books.end) == set(WINDOWS)
    for u, ends in books.end.items():
        n = len(ends)-1
        k = (n-1)//4
        a, b, c, d = ((u, i) for i in (1, 1+k, n-k, n))
        assert root[a] == root[b]
        early = phase[b]-phase[a]
        floor = lower_bounds(graph, root[c])[root[d]]+phase[d]-phase[c]
        e, l = ends[1+k]-ends[1], ends[n]-ends[n-k]
        assert early % 2 == floor % 2 == 0
        assert (k, e, early//2, l, floor//2) == WINDOWS[u]
        assert e*floor > 4*l*early > 0
    for i, j, k, l, left, right in ((76, 77, 76, 77, 1, 3), (640, 642, 573, 574, 4, 1)):
        for a, b in ((i, k), (j, l)):
            assert root[144, a] == root[146, b]
            assert phase[144, a] == phase[146, b]
        assert books.end[144][j]-books.end[144][i] == left
        assert books.end[146][l]-books.end[146][k] == right
