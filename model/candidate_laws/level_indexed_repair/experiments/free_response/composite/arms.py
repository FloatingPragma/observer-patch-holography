"""Two outgoing arms selected on the working contacts before release."""

from collections import deque
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "verify.py"))
small = runpy.run_path(str(HERE / "levels.py"))
ROLES = "WUVZXABCNY"


def layouts():
    for level in range(1, 5):
        chart = small["geometry"](level)
        selected = small["survey"](chart)[2]
        homes, options = selected["forced" if level == 4 else "choice"]
        group = small["registers"](homes)
        q = {2 * j: v for j, v in options["fit"].items() if v}
        yield level, tuple(group), q, lambda i: small["contacts"](chart, i), lambda i: i // 2 in chart
    for group in lab["book"](HERE / "books.json.gz")["guides"]:
        yield 202, tuple(group), lab["Q"], lab["contacts"], lab["working"]


def trials(gaps=False):
    if gaps:
        for a, b in product(ROLES, repeat=2):
            for gap in (*range(8), "serial"):
                yield gap, a + b
        return
    for a, b in combinations_with_replacement(ROLES, 2):
        yield "pair", a + b
        yield "blank", a + b
    for a, b in product(ROLES, repeat=2):
        yield "serial", a + b


def radii(level):
    return {1: (5, 8), 2: (8, 20)}.get(level, (8, 24))


def donor_cases(level, radius, priority):
    for arm in "WVZ":
        yield arm, "WUXCY", [(0, "WW")] if arm == "W" else [(0, "W" + arm), (2, arm + "W")]
    if (level, radius, priority) == (1, 5, 0):
        for n in range(6):
            for pattern in combinations(ROLES, n):
                for arm in "WVZ":
                    yield arm, "".join(pattern), [(0, "W" + arm)]


def explore(starts, neighbours, depth, blocked=()):
    tree = {}
    pending = deque((i, (i,)) for i in starts)
    while pending:
        i, path = pending.popleft()
        if i in tree or i in blocked:
            continue
        tree[i] = path
        if len(path) <= depth:
            for j in neighbours(i):
                if j not in tree:
                    pending.append((j, path + (j,)))
    return tree


def wiring(group, contacts, working, radius, gaps=False):
    w, u, v, z, x, a, b, c, n, y = group
    k, = set(contacts(x)) - {u, y}
    h, bridge = (contacts(k)[(contacts(k).index(x) + t) % 3] for t in (1, 2))

    def adjacent(i):
        return [j for j in contacts(i) if working(j)]

    core = set(group)
    feeds = {j for i in core for j in adjacent(i)} - core - {k}
    feeds.add(bridge)
    distance = {i: len(p) - 1 for i, p in explore(group, adjacent, radius).items()}
    assert working(bridge) and working(h) and h not in feeds
    # K's first output has its own arm. Its second joins the other
    # outlets. Keep both detector pairs at fixed working distances.
    candidates = explore([h], adjacent, radius + 3, core | feeds | {k})
    for j, path in candidates.items():
        if distance.get(j) != radius:
            continue
        left = (k,) + path
        if distance[left[-3]] != radius - 2:
            continue
        avoid = core | set(left)
        toward = explore([bridge], adjacent, 2 * radius + 8, avoid)
        for t, route in toward.items():
            if distance.get(t) != radius:
                continue
            right = route[-3:]
            if not all(distance[i] == radius - 2 + m for m, i in enumerate(right)):
                continue
            tree = explore(right[:1], adjacent, 2 * radius + 10, avoid | set(right[1:]))
            if not feeds <= tree.keys():
                continue
            edges = {w: u, u: w, v: a, z: n, a: b, b: c, c: u, n: y, y: x, x: k}
            if gaps:
                edges[u] = x
                edges[z], = set(contacts(z)) - {w, n}
                assert working(edges[z])
            for p in (left, right, *(tree[f][::-1] for f in feeds)):
                for i, j in zip(p, p[1:]):
                    assert edges.setdefault(i, j) == j
            return edges, (left[-3], right[0]), (left[-1], right[-1])
    raise ValueError((w, radius))
