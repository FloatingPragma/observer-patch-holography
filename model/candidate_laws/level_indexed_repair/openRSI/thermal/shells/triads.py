"""Sharp delay ranges for the three receipt books. See TRIADS.md."""

from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
Replay = W["Replay"]
D, SLOTS = W["D"], W["SLOTS"]
ROLES = (19, 23, 40)
STEP = {19: 12, 23: 36, 40: 12}

# First tested grant with positive lower bound, source X, zero and
# positive path comparisons (i, k, m, j), posts at 23 inclusive.
PATHS = {
    (False, 3, 10): (20, 40, (1, 3, 3, 2), (4, 12, 14, 5), (22, 26)),
    (False, 3, 38): (20, 40, (1, 3, 3, 2), (4, 13, 15, 6), (24, 28)),
    (False, 21, 10): (40, 40, (1, 3, 3, 2), (7, 22, 24, 9), (42, 46)),
    (False, 21, 38): (40, 19, (2, 10, 10, 4), (5, 17, 20, 7), (33, 38)),
    (True, 3, 38): (40, 19, (8, 28, 28, 10), (5, 17, 19, 7), (33, 37)),
    (True, 21, 10): (60, 19, (11, 37, 37, 13), (5, 18, 20, 7), (35, 38)),
    (True, 21, 38): (40, 19, (2, 10, 10, 4), (5, 17, 20, 7), (33, 38)),
}


def advances(r, signed=False):
    """Match each receipt to its issue on that link, retaining all three marks."""
    known = {u: dict.fromkeys(ROLES, 0) for u in D}
    pos = dict.fromkeys(D, 0)
    queue = {(u, v): [] for u in D for v in D[u] if v}
    used = dict.fromkeys(queue, 0)
    edges = {p: {} for p in permutations(ROLES, 2)}
    while True:
        progress = False
        for u, w in r.words.items():
            while pos[u] < len(w):
                code = w[pos[u]]
                if signed and u == 23 and code < 3:
                    known[u][u] += 1
                if code < 3:
                    v = D[u][code]
                    if v:
                        queue[u, v].append(known[u].copy())
                else:
                    v = SLOTS[r.rev, u][code - 3]
                    if used[v, u] == len(queue[v, u]):
                        break
                    incoming = queue[v, u][used[v, u]]
                    used[v, u] += 1
                    if u in ROLES:
                        known[u][u] += 1
                    for s, i in incoming.items():
                        if i > known[u][s]:
                            known[u][s] = i
                            if u in ROLES:
                                edges[s, u][i] = known[u][u]
                pos[u] += 1
                progress = True
        if not progress:
            break
    assert all(pos[u] == len(w) for u, w in r.words.items())
    assert all(used[p] == len(q) for p, q in queue.items())
    for p, marks in zip(((40, 19), (19, 40)), r.local(), strict=True):
        jumps = {
            n: i + 1 for i, n in enumerate(marks) if n and (not i or marks[i - 1] != n)
        }
        assert jumps == edges[p]
    return edges, known


def paths(r, edges, key, n):
    """Both paths use exactly the same endpoint events."""
    if key not in PATHS or n < PATHS[key][0]:
        return 0, [None]
    _, x, zero, positive, posts = PATHS[key]
    y = 40 if x == 19 else 19
    for i, k, m, j in (zero, positive):
        assert edges[x, y][i] == j
        assert edges[x, 23][i] == k
        assert edges[23, y][m] == j
    _, k, m, _ = positive
    assert zero[1] == zero[2] and m - k == (3 if key[1:] == (21, 38) else 2)
    book = r.words[23]
    receipts = [i for i, c in enumerate(book, 1) if c >= 3]
    first, last = posts
    assert (receipts[k - 1], receipts[m - 1]) == posts
    assert first >= 2
    # Each code at 23 uniquely identifies a sign and the other party.
    assert len(set(D[23])) == len(set(SLOTS[r.rev, 23])) == 3
    assert (
        len({bytes(book[j - 2 : j]) for j in range(first, last + 1)})
        == last - first + 1
    )
    return m - k, [(x, y), (23, y), (x, 23)]


# Each row gives a period in comparison units, then six positive
# lower delays in the order 19→23, 19→40, 23→19, 23→40, 40→19, 40→23.
BOUNDS = {
    (False, 3, 10): (
        (44, 6, 9, 1, 1, 2, 1),
        (40, 4, 7, 1, 1, 4, 1),
        (48, 7, 10, 1, 1, 4, 1),
    ),
    (False, 3, 38): (
        (50, 8, 11, 1, 1, 3, 2),
        (48, 6, 9, 1, 1, 5, 2),
        (48, 7, 10, 1, 1, 4, 1),
    ),
    (False, 21, 10): (
        (55, 10, 13, 1, 1, 3, 2),
        (53, 8, 11, 1, 1, 5, 2),
        (61, 11, 14, 1, 1, 4, 1),
    ),
    (False, 21, 38): (
        (42, 6, 7, 1, 1, 2, 1),
        (48, 6, 10, 1, 1, 2, 1),
        (40, 4, 8, 1, 1, 2, 1),
    ),
    (True, 3, 10): ((54, 8, 11, 1, 1, 5, 1),),
    (True, 3, 38): (
        (50, 8, 9, 1, 1, 5, 1),
        (59, 10, 13, 1, 1, 5, 1),
        (50, 7, 10, 1, 1, 5, 1),
    ),
    (True, 21, 10): (
        (61, 11, 12, 1, 1, 5, 1),
        (67, 12, 15, 1, 1, 5, 1),
        (64, 11, 14, 1, 1, 5, 1),
    ),
    (True, 21, 38): (
        (46, 1, 2, 6, 1, 8, 1),
        (52, 6, 10, 1, 1, 3, 1),
        (44, 4, 8, 1, 1, 3, 1),
    ),
}
SHORT = {
    (True, 3, 38, 20): (0, 6, 8, 1, 1, 5, 1),
    (True, 21, 10, 20): (0, 8, 10, 1, 1, 3, 1),
    (True, 21, 10, 40): (0, 12, 15, 1, 1, 5, 1),
}

# Same comparison with equally spaced signed entries in the test window.
SIGNED = {
    (False, 3, 10): (
        (88, 12, 18, 3, 3, 4, 1),
        (80, 8, 14, 3, 3, 8, 1),
        (92, 13, 19, 3, 3, 8, 1),
    ),
    (False, 3, 38): (
        (98, 15, 23, 3, 4, 4, 1),
        (94, 11, 19, 3, 4, 8, 1),
        (106, 15, 23, 3, 4, 8, 1),
    ),
    (False, 21, 10): (
        (108, 19, 27, 3, 4, 4, 1),
        (104, 15, 23, 3, 4, 8, 1),
        (132, 23, 31, 3, 4, 8, 1),
    ),
    (False, 21, 38): (
        (86, 12, 15, 3, 3, 4, 1),
        (96, 12, 19, 3, 2, 5, 2),
        (80, 8, 16, 3, 3, 4, 1),
    ),
    (True, 3, 38): (
        (102, 16, 20, 3, 4, 9, 1),
        (109, 18, 24, 3, 2, 9, 1),
        (100, 13, 21, 3, 4, 9, 1),
    ),
    (True, 21, 10): (
        (121, 21, 25, 3, 4, 9, 1),
        (137, 24, 32, 3, 2, 9, 1),
        (134, 21, 31, 3, 4, 9, 1),
    ),
    (True, 21, 38): (
        (90, 12, 15, 3, 3, 5, 1),
        (96, 12, 19, 3, 2, 5, 1),
        (84, 8, 16, 3, 3, 5, 1),
    ),
}

# Minimum receipt spread. Split each tight receipt gap evenly by posts.
TIGHT = {
    (False, 3, 10): (
        (132, 18, 27, 3, 3, 6, 3),
        (120, 12, 21, 3, 3, 12, 3),
        (144, 21, 30, 3, 3, 12, 3),
    ),
    (False, 3, 38): (
        (150, 24, 34, 3, 4, 8, 5),
        (144, 18, 28, 3, 4, 14, 5),
        (144, 21, 31, 3, 4, 11, 2),
    ),
    (False, 21, 10): (
        (165, 30, 40, 3, 4, 8, 5),
        (159, 24, 34, 3, 4, 14, 5),
        (183, 33, 43, 3, 4, 11, 2),
    ),
    (False, 21, 38): (
        (96, 13, 16, 3, 3, 5, 2),
        (108, 13, 21, 3, 2, 6, 3),
        (92, 9, 18, 3, 3, 5, 2),
    ),
    (True, 3, 38): (
        (144, 23, 27, 3, 4, 13, 1),
        (159, 27, 35, 3, 2, 13, 1),
        (144, 20, 30, 3, 4, 13, 1),
    ),
    (True, 21, 10): (
        (226, 42, 46, 3, 4, 16, 1),
        (244, 45, 55, 3, 2, 17, 2),
        (238, 42, 54, 3, 4, 16, 1),
    ),
    (True, 21, 38): (
        (100, 13, 16, 3, 3, 6, 1),
        (108, 13, 21, 3, 2, 6, 1),
        (96, 9, 18, 3, 3, 6, 1),
    ),
}


def dates(edges, counts, frontier, signature, vary, budget, *, order=None, window=None):
    """A constraint (u,v,d) means that v is at least d later than u."""
    period, *bases = signature
    graph = []
    for s, n in counts.items():
        for i in range(1, n):
            graph.append(((s, i), (s, i + 1), 1))
    for pair, lo in zip(permutations(ROLES, 2), bases, strict=True):
        s, t = pair
        assert lo > 0
        hi = lo + (budget if pair == vary else 0)
        for i, j in edges[pair].items():
            graph.extend([((s, i), (t, j), lo), ((t, j), (s, i), -hi)])
    step = STEP
    if order is not None:
        step = {**STEP, 23: 72}
        for (s, t), items in order.items():
            for i, j in items.items():
                graph.append(((s, i), (t, j), 1))
        first, gaps, receipts, minimum = window
        for i, gap in enumerate(gaps, first):
            graph.extend([((23, i), (23, i + 1), gap), ((23, i + 1), (23, i), -gap)])
        for u, v in zip(receipts, receipts[1:]):
            graph.append(((23, u), (23, v), minimum))
    for s, i in frontier:
        src, tgt = (s, i), (s, i + step[s])
        assert period > 0
        graph.extend([(src, tgt, period), (tgt, src, -period)])
    clock = {(s, i): 0 for s, n in counts.items() for i in range(1, n + 1)}
    for _ in range(len(clock)):
        changed = False
        for u, v, d in graph:
            if clock[u] + d > clock[v]:
                changed = True
                clock[v] = clock[u] + d
        if not changed:
            break
    assert all(clock[v] - clock[u] >= d for u, v, d in graph)
    for pair, items in edges.items():
        s, t = pair
        ds = [clock[t, j] - clock[s, i] for i, j in items.items()]
        assert min(ds) > 0
        assert max(ds) - min(ds) == (budget if pair == vary else 0)
    return clock


def seam(opening, key, n, signed=False):
    rev, a, b = key
    head, period, *_ = W["CASES"][a, b]
    left = Replay(opening, rev, a, n, b, n).run(head + period)
    right = Replay(opening, rev, a, n, b, n).run(head + 2 * period)
    assert all(left.full.values()) and all(right.full.values())
    assert left.hand == right.hand and left.lane == right.lane
    for u in D:
        assert left.stock[u] - right.stock[u] == (40 if u in (a, b) else 0)
    edges, before = advances(left)
    paths(left, edges, key, n)
    _, after = advances(right)
    for u in D:
        for s in ROLES:
            assert 0 < before[u][s] and before[u][s] + STEP[s] == after[u][s]
    frontier = {(s, i) for row in before.values() for s, i in row.items()}
    if not signed:
        return frontier
    positions = posts(left)
    frontier = {(s, positions[i] if s == 23 else i) for s, i in frontier}
    _, start = advances(left, True)
    _, end = advances(right, True)
    for u in D:
        assert 0 < start[u][23] and start[u][23] + 72 == end[u][23]
        frontier.add((23, start[u][23]))
    return frontier


def posts(r):
    return [0] + [i for i, v in enumerate(r.words[23], 1) if v >= 3]


def instrument(r, opening, key, n, edges, choices, counts):
    # Keep the receipt delays. Add all causal relations involving 23's
    # intervening issues, whose dates are now constrained as well.
    pos = posts(r)
    moved = {}
    for (s, t), items in edges.items():
        moved[s, t] = {
            (pos[i] if s == 23 else i): (pos[j] if t == 23 else j)
            for i, j in items.items()
        }
    order, known = advances(r, True)
    assert known[23][23] == len(r.words[23])
    counts = {**counts, 23: len(r.words[23])}
    frontier = seam(opening, key, n, True) if n >= 100 else set()
    first, last = PATHS[key][-1]
    gap = 2 if key == (True, 21, 10) else 1
    for pair, signature in zip(choices, SIGNED[key], strict=True):
        dates(
            moved,
            counts,
            frontier,
            signature,
            pair,
            (last - first) * gap,
            order=order,
            window=(first, [gap] * (last - first), pos[1:], 1),
        )
    # Test the joint boundary. All tight receipt intervals have the same
    # duration, containing either one or d gaps in the signed book.
    d = {4: 2, 5: 3, 6: 2}[last - first + 1]
    cut = [i for i in pos if first <= i <= last]
    widths = [v - u for u, v in zip(cut, cut[1:])]
    assert sorted(widths) == {4: [1, 2], 5: [1, 3], 6: [1, 2, 2]}[last - first + 1]
    unit = 2 if key == (True, 21, 10) else 1
    minimum = unit * d
    gaps = [minimum // w for w in widths for _ in range(w)]
    assert sum(gaps) == minimum * len(widths)
    grid = [0]
    for g in gaps:
        grid.append(grid[-1] + g // unit)
    assert {j - i for i in grid for j in grid if j > i} == set(range(1, grid[-1] + 1))
    for pair, signature in zip(choices, TIGHT[key], strict=True):
        dates(
            moved,
            counts,
            frontier,
            signature,
            pair,
            sum(gaps),
            order=order,
            window=(first, gaps, pos[1:], minimum),
        )


def check():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [row[0] for row in data] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    controls = {}
    verified = 0
    for config, opening, *cases in data:
        rev = config[0]
        native = {tuple(menu): (words, raw) for menu, words, raw in cases}
        for a, b in W["CASES"]:
            key = rev, a, b
            for n in (20, 40, 60, 80, 100, 120):
                r = Replay(opening, rev, a, n, b, n).finish()
                if n <= 80:
                    assert r.report() == native[a, n, b, n]
                if (a, b) == (3, 10):
                    views = r.words[19], r.words[40], r.raw
                    assert views == controls.setdefault(n, views)
                edges, known = advances(r)
                counts = {s: known[s][s] for s in ROLES}
                budget, choices = paths(r, edges, key, n)
                frontier = seam(opening, key, n) if n >= 100 else set()
                for mode, pair in enumerate(choices):
                    signature = SHORT.get((*key, n), BOUNDS[key][mode])
                    dates(edges, counts, frontier, signature, pair, budget)
                    verified += 1
                if budget:
                    instrument(r, opening, key, n, edges, choices, counts)
                    verified += 2 * len(choices)
    print(
        f"32 native trials with eight books each, 16 recurrence bases and {verified} exact date assignments checked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
