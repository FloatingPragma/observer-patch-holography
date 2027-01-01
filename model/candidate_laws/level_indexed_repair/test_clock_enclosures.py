"""Cross-check two-clock timing by ticket paths and a separate date solver."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

import pytest

from .experiments.clock_enclosures import read


def by_tickets(row):
    """The selected routes can miss information arriving through other paths."""
    outgoing = defaultdict(list)
    degree = {}
    sent, received, pulses = defaultdict(list), defaultdict(list), defaultdict(list)
    alarm = {0: row["side"][0], row["B"]: row["side"][1]}

    def arc(x, y):
        outgoing[x].append(y)
        degree[y] += 1

    books = {int(s): bytes.fromhex(book) for s, book in row["books"].items()}
    for u, book in books.items():
        s = str(u)
        pending = False
        for i, word in enumerate(book):
            node = (u, i)
            degree[node] = 0
            if i:
                arc((u, i-1), node)
            op = word % 8
            if op < 3:
                sent[u, row["links"][s][op]].append(node)
                if pending:
                    pulses[u].append(node)
                    pending = False
            else:
                v = row["incoming"][s][op-3]
                received[v, u].append(node)
                pending |= v == alarm.get(u)
    for (u, v), issues in sent.items():
        if str(v) in row["books"]:
            for a, b in zip(issues, received[u, v], strict=True):
                assert books[u][a[1]] >> 3 == books[v][b[1]] >> 3
                arc(a, b)
    assert all(str(u) not in row["books"] or (u, v) in sent for u, v in received)

    ticks = pulses[0], pulses[row["B"]]
    past = {node: [-1, -1] for node in degree}
    for side, chain in enumerate(ticks):
        for i, node in enumerate(chain):
            past[node][side] = i
    ready = deque(node for node, d in degree.items() if not d)
    while ready:
        u = ready.popleft()
        for v in outgoing[u]:
            for i in (0, 1):
                past[v][i] = max(past[v][i], past[u][i])
            degree[v] -= 1
            if not degree[v]:
                ready.append(v)
    assert not any(degree.values())
    return [past[v][0] for v in ticks[1]], [past[v][1] for v in ticks[0]]


def test_separated_clocks():
    first = {}
    all_first = {}
    primary = {
        (4, 3): (F(153, 151), F(776, 779)),
        (4, 5): (F(74, 69), F(746, 751)),
        (5, 3): (1, F(57, 55)),
        (5, 5): (F(579, 583), F(146, 143)),
    }
    for row in read.records("separated"):
        d = row["d"]
        routes = row["routes"]
        assert all(len(p) == d+1 and (p[0], p[-1]) == (0, row["B"]) for p in routes)
        assert all(row["side"][0] != p[1] and row["side"][1] != p[-2] for p in routes)
        chosen = read.observations(row)
        ab, ba = read.compare(*chosen)
        left, right = by_tickets(row)
        assert all(i <= j for i, j in zip(left+right, ab+ba, strict=True))
        n, scored, misses = read.forecast(ab, ba, d)
        first[row["level"], row["stock"], d] = n
        assert read.forecast(left, right, d)[0] == n
        full = read.observations(row, False)
        assert any(p[:n+1] != q[:n+1] for p, q in zip(chosen, full))
        all_groups = read.compare(*full)
        corrected = read.forecast(*all_groups, d)[0]
        all_first[row["level"], row["stock"], d] = corrected
        assert n < corrected < min(map(len, all_groups))
        a, b, _, _ = read.bounds(ab, ba)
        if row["stock"] == 4 and row["level"] in (4, 5):
            assert (a, b) == primary[row["level"], d]
            if row["B"] == 531:
                x, y = chosen
                assert [x[i] for i in (0, 5, 507, 512)] == [
                    (3, 0), (18, 12), (1524, 1518), (1539, 1533)
                ]
                assert (y[3], y[510]) == ((12, 3), (1533, 1524))
            assert (scored, misses) == (1026, 0)
            assert ab[:513] == left[:513] and ba[:513] == right[:513]
            assert read.bounds(read.window(ab, 513), read.window(ba, 513))[:2] == (
                F(512-d, 512), F(512-d, 512)
            )
            assert a*b > 1
        else:
            assert misses
    levels = (2, 3, 4, 5, 202)
    assert len(first) == 20
    assert [(first[l, 4, 3], first[l, 4, 5]) for l in levels] == [
        (149, 149), (82, 82), (779, 750), (574, 576), (342, 342)
    ]
    assert [(first[l, 3, 3], first[l, 3, 5]) for l in levels] == [
        (73, 73), (1, 47), (1, 357), (1, 260), (148, 148)
    ]
    assert [(all_first[l, 4, 3], all_first[l, 4, 5]) for l in levels] == [
        (264, 264), (201, 199), (872, 815), (622, 632), (411, 367)
    ]


def test_at_one_reader():
    # Project each local book onto the two payers. Look for a shared
    # issue, an issue marked by just one payer and a second shared issue.
    checked = set()
    missed = []
    first_books = {}
    for row in read.records("separated"):
        for who in (0, row["B"]):
            s = str(who)
            key = row["level"], row["stock"], who
            if key in first_books:
                assert who == 0 and first_books[key] == row["books"][s]
                continue
            first_books[key] = row["books"][s]
            groups = []
            seen = set()
            count = 0
            for word in bytes.fromhex(row["books"][s]):
                op = word % 8
                if op >= 3:
                    count += 1
                    seen.add(row["incoming"][s][op-3])
                elif seen:
                    groups.append((count, seen))
                    seen = set()
            pairs = {(p, q): (x, y) for (p, q), x, y in read.local_clocks(row, who)}
            if key == (202, 4, 0):
                assert pairs[3, 5] == ((1049, 1053), (771, 776))
            for p, q in combinations(sorted(row["incoming"][s]), 2):
                kept = [(c, g & {p, q}) for c, g in groups if g & {p, q}]
                singles = {}
                for (u, a), (_, b), (v, f) in zip(kept, kept[1:], kept[2:]):
                    if a == f == {p, q} and len(b) == 1:
                        singles.setdefault(next(iter(b)), (u, v))
                assert pairs[p, q] == (singles.get(q), singles.get(p))
                if len(singles) < 2:
                    missed.append((key, p, q))
                checked.add((key, p, q))
    assert len(checked) == 90
    assert sorted(missed) == [((5, stock, 2067), 12, q) for stock in (3, 4) for q in (2070, 2076)]


def test_adjacent_extremes():
    counts = [(1, 1), (0, 0), (19, 8), (12, 23), (10, 10), (18, 11)]
    expected = [(2, 2), (F(17, 12), 1), (2, 2), (F(5, 2), F(11, 4)), (2, 2), (2, 2)]
    for (key, _, pair), ratios in zip(read.records("plain"), expected, strict=True):
        x, y = (read.ticks(book, m) for _, book, m in pair)
        left, right = read.compare(x, y)
        for out, back, expected_count in ((left, right, counts[key[0]][0]),
                                         (right, left, counts[key[0]][1])):
            # The last two inner ticks must themselves fit.
            starts = [v for v, stop in enumerate(out[1:]) if stop >= 2 and back[stop-2] >= v]
            assert starts == list(read.doubles(out, back))
            assert len(starts) == expected_count
        a, b, (u, i, v, j), (p, q, r, s) = read.bounds(left, right)
        assert (a, b) == ratios
        assert right[u] >= v and left[j] >= i and a == F(i-u, j-v)
        assert left[r] >= p and right[q] >= s and b == F(s-r, q-p)
        if key[0] == 4:
            assert right[1080] >= 1059 and left[1061] >= 1084
            assert left[1206] >= 1221 and right[1222] >= 1208
            for n in (941, 942):
                lo, rev, *_ = read.bounds(read.window(left, n), read.window(right, n))
                assert (lo*rev < 1) == (n == 941)


def feasible(left, right, x, y, num, den):
    """Try to assign dates directly. Tick ranges are [T, (num/den)T]."""
    m = len(right)
    size = m + len(left)
    # Multiply integral cycle weights by more than the length of a simple cycle.
    # This leaves room for one unit of slack on each strict crossing.
    scale = size + 1
    edges = []
    for base, ticks in ((0, x), (m, y)):
        for t, h in enumerate(ticks):
            a = base + t
            edges.extend(((a, a+1, h*den*scale), (a+1, a, -h*num*scale)))
    edges.extend((i, m+j, 1) for j, i in enumerate(left) if i >= 0)
    edges.extend((m+v, u, 1) for u, v in enumerate(right) if v >= 0)
    dates = [0]*size
    for _ in range(size):
        changed = False
        for i, j, w in edges:
            if dates[j] < dates[i] + w:
                dates[j] = dates[i] + w
                changed = True
        if not changed:
            return True
    return False


def brute_ratio(left, right):
    return max((
        F(i-u, j-v)
        for j, i in enumerate(left)
        for u, v in enumerate(right)
        if 0 <= v < j and u < i
    ), default=0)


def test_two_chain_theorem():
    cases = 0
    for m, n in product(range(1, 5), repeat=2):
        for left in combinations_with_replacement(range(-1, m), n):
            for right in combinations_with_replacement(range(-1, n), m):
                if any(right[i] >= j for j, i in enumerate(left) if i >= 0):
                    continue
                a, b, *_ = read.bounds(left, right)
                assert a == brute_ratio(left, right)
                assert b == brute_ratio(right, left)
                for xs, ys in (((1, 1, 1), (1, 1, 1)), ((1, 4, 2), (3, 2, 1)),
                               ((7, 3, 9), (9, 5, 4))):
                    x, y = xs[:m-1], ys[:n-1]
                    for num, den in ((1, 1), (3, 2), (2, 1), (5, 1)):
                        fits = feasible(left, right, x, y, num, den)
                        assert fits == read.admits(left, right, x, y, num, den)
                        if xs == ys:
                            assert fits == (max(a, b)*den < num)
                        cases += 1
    assert cases == 39768


def test_invalid_reports():
    for bad in ([2, 2], [-2, 0], [1, 0], [0, 1]):
        with pytest.raises(ValueError):
            read.admits(bad, [0, 0], [1], [1])


def test_single_tick_counterexample():
    # Work in doubled coordinates with squared spatial distances.
    for d, (pa, pb) in product((3, 5), ((1, 1), (3, 5), (13, 5), (1, 100), (100, 1))):
        period, short = max(pa, pb), min(pa, pb)
        amplitude_sq = period**2 - short**2
        radius_sq = ((d-1)*period)**2
        assert radius_sq > amplitude_sq >= 0
        assert (2*period)**2 - 4*amplitude_sq == (2*short)**2
        for gap in range(-512, 513):
            dt = (2*gap - 1)*period
            assert dt**2 != radius_sq
            assert (dt > 0 and dt**2 > radius_sq) == (gap >= (d+1)//2)
            assert (dt < 0 and dt**2 > radius_sq) == (-gap >= (d-1)//2)
