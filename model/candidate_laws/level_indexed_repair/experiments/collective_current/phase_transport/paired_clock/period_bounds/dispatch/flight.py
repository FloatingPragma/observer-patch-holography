"""Equal flight on three links. Exact integer certificates on the train archive."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
A, B, C, U, V = (BASE[k] for k in "ABCUV")
STEP = BASE["PATTERN"]["LAB"]["LAB"]["step"]
LINKS = {frozenset(pair) for pair in ((B, U), (U, V), (V, A))}


def station(q, x):
    # A sufficient subclass for all witnesses, with even the origins retained.
    return (0 if x in (A, B, C) else q, x)


def constraints(links=LINKS, only=None):
    """Write t(y,j) > t(x,i) + s*d using every fixed event in each book."""
    edges, sends = set(), {}
    for (level, rot, desc, j, q), books, marks in BASE["PATTERN"]["LAB"]["records"](True):
        if level != 202 or q not in BASE["MASKS"] or (only is not None and q != only):
            continue
        assert (rot, desc, j, len(books)) == (1, True, 4, 85)
        for x, i, y, n in BASE["comparisons"](books, marks):
            edges.add((station(q, x), i, station(q, y), n, 0))

        arrivals = {}
        for y, word in books.items():
            ordinal = Counter()
            for n, op in enumerate((a for a in word if a >= 3), 1):
                x = STEP(y, op - 3)
                ordinal[x] += 1
                arrivals[x, y, ordinal[x]] = n

        for x, word in books.items():
            previous = None
            ordinal = Counter()
            i = 0
            for op in word:
                fixed = True
                if op >= 3:
                    i += 1
                    current = (station(q, x), i, 0)
                else:
                    y = STEP(x, op)
                    if y not in books:
                        continue
                    ordinal[y] += 1
                    n = arrivals[x, y, ordinal[y]]
                    fixed = links is None or frozenset((x, y)) in links
                    if fixed:
                        sends[q, x, y, n] = i
                    # A fixed issue is dated by its delivery minus d.
                    # For a free issue, delivery is only an upper bound.
                    current = (station(q, y), n, int(fixed))
                if previous:
                    a, m, c = previous
                    b, n, e = current
                    edges.add((a, m, b, n, e - c))
                if fixed:
                    previous = current
    return edges, sends


def witness(edges, periods, delay, margin=0, patterns=None, equalities=()):
    """Find an assignment by raising integer lower bounds, then check it."""
    graph = defaultdict(dict)

    def bound(a, b, length):
        graph[a][b] = max(length, graph[a].get(b, length))

    for x, i, y, j, s in edges:
        k, r = divmod(i - 1, 12)
        m, t = divmod(j - 1, 12)
        bound((x, r), (y, t), k * periods[x] - m * periods[y] + s * delay + margin)
    for x, gaps in (patterns or {}).items():
        assert len(gaps) == 12 and sum(gaps) == periods[x]
        for r, gap in enumerate(gaps[:-1]):
            bound((x, r), (x, r + 1), gap)
            bound((x, r + 1), (x, r), -gap)

    for x, i, y, j, span in equalities:
        k, r = divmod(i - 1, 12)
        m, t = divmod(j - 1, 12)
        length = k * periods[x] - m * periods[y] + span
        bound((x, r), (y, t), length)
        bound((y, t), (x, r), -length)

    values = dict.fromkeys(graph, 0)
    queue = deque(graph)
    pending = set(queue)
    count = Counter()
    while queue:
        a = queue.popleft()
        pending.remove(a)
        for b, w in graph[a].items():
            if values[b] < values[a] + w:
                values[b] = values[a] + w
                count[b] += 1
                assert count[b] <= len(graph), "Witness search did not converge"
                if b not in pending:
                    pending.add(b)
                    queue.append(b)

    def date(x, i):
        k, r = divmod(i - 1, 12)
        return values[x, r] + periods[x] * k

    assert all(date(y, j) - date(x, i) == span for x, i, y, j, span in equalities)
    assert delay >= margin >= 0 and min(periods.values()) > 0
    assert all(date(x, i) + s * delay + margin <= date(y, j)
               for x, i, y, j, s in edges)
    for x, gaps in (patterns or {}).items():
        assert all(date(x, i + 1) - date(x, i) == g for i, g in enumerate(gaps, 1))


def check():
    edges, sends = constraints()
    assert len(sends) == 226
    sites = {x for x, _, _, _, _ in edges}
    assert len(sites) == 3 + 4 * 82
    # Weak endpoint witnesses for the original period bounds, both at d=0.
    lower = dict.fromkeys(sites, 11)
    lower[0, A], lower[0, B] = 12, 10
    upper = dict.fromkeys(sites, 10)
    upper[0, A], upper[0, B], upper[25, U] = 9, 11, 11
    for periods in (lower, upper):
        witness(edges, periods, 0)

    # Mask 19 forces A15 + 2d < U15 < U16 < B16 + d and B21 + 3d < A21.
    assert sends[19, A, V, 15] == 15 and sends[19, V, U, 15] == 16
    assert sends[19, B, U, 16] == 15 and sends[19, B, U, 20] == 21
    assert sends[19, U, V, 20] == 21 and sends[19, V, A, 21] == 21

    # P = 24 in units of 1000. Check both extremes and one strict interior.
    periods = dict.fromkeys(sites, 24000)
    for a in ((2, 2, 2), (1, 1, 4), (1, 4, 1), (4, 1, 1)):
        patterns = {(0, x): (2000,) * 12 for x in (B, C)}
        patterns[0, A] = tuple(g * 1000 for g in a) * 4
        assert sum(patterns[0, A][2:8]) - sum(patterns[0, B][3:8]) == 4 * 500
        for delay, margin in ((0, 0), (250, 1), (500, 0)):
            witness(edges, periods, delay, margin, patterns)
    return len(sends)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "payments on three links, one reciprocal flight")
    print("Period endpoints retained. All four A patterns admit 0 < d/P < 1/48.")
