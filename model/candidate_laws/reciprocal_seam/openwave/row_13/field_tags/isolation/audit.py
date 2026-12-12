"""Sharp support restrictions after both openings, with arbitrary radiation."""

from itertools import combinations, permutations, product, pairwise
import json
import sys
import networkx as nx
import numpy as np
from .....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ....row_04.equal_visit import acquire
from ....row_12.production_current.measure import colour_arms
from ...radiation_exchange import spectrum

TIPS = (33, 35, 14, 15, 29, 31)
SITES = (32, 17, 70, 19)
CORE = set(TIPS + SITES[:3])
ALL = CORE | {19}
PAIR = (17, 19)


def source(g):
    initial = [0] * 80
    for i in TIPS:
        initial[i] = 1
    initial[32] = initial[17] = 6

    def enabled(x):
        return {tuple(sorted((i, j))) for i, j in g.edges if {x[i], x[j]} == {0, 6}}

    pairs = {(32, 70), PAIR}
    assert enabled(initial) == pairs
    histories = {}
    for a, b in permutations(pairs):
        outcomes = []
        for u, v in product(repair_terms(6, 0), repeat=2):
            x = initial.copy()
            x[a[0]], x[a[1]] = u.left, u.right
            assert enabled(x) == {b}
            x[b[0]], x[b[1]] = v.left, v.right
            assert not enabled(x)
            assert abs(4 * u.amplitude * v.amplitude) == 1
            key = tuple(i for i in SITES if x[i] == 5)
            outcomes.append(key)
            assert histories.setdefault(key, x) == x
        assert len(set(outcomes)) == 4 and all(outcomes.count(k) == 4 for k in outcomes)
    return sorted(histories.values())


def matching(links, C, q):
    choices = [
        (i, j, int(q[j] - q[i]), k) for k, (i, j) in enumerate(links) if q[i] != q[j]
    ]
    found = []

    def visit(occupied, start, word, curl):
        count = 0
        for n in range(start, len(choices)):
            i, j, v, k = choices[n]
            if i in occupied or j in occupied:
                continue
            row = word + [(i, j, v)]
            z = curl + v * C[k]
            if not z.any():
                found.append(row)
            count += 1 + visit(occupied | {i, j}, n + 1, row, z)
        return count

    tested = visit(set(), 0, [], 0)
    assert tested == 584 and found == [[(17, 19, int(q[19] - q[17]))]]
    return tested


def supports(g, D, C, edges):
    # Every connected support through three edges is a tree (girth five).
    current = {frozenset((u,)) for u in g}
    for width in (1, 2, 3):
        current = {s | {v} for s in current for u in s for v in g[u] if v not in s}
        for s in current:
            vertices = sorted(s)
            idx = [j for j, (a, b) in enumerate(edges) if {a, b} <= s]
            assert len(idx) == width
            if not s & ALL:
                continue
            # Row i sums the divergence on the component cut by edge i.
            block = D[np.ix_(vertices, idx)]
            cut = []
            for j in idx:
                h = g.subgraph(s).copy()
                u, v = edges[j]
                h.remove_edge(u, v)
                nodes = nx.node_connected_component(h, u)
                cut.append([int(k in nodes) for k in vertices])
            assert np.array_equal(np.array(cut) @ block, np.eye(width))
            yield width, vertices, C[idx].T @ cut


def connected(support, g, x):
    # Full local permutations include every allowed inventory assignment.
    changed = set()
    exits = set()
    for width, v, K in support:
        q = np.array([Q[x[i]] for i in v])
        for perm in permutations(range(len(v))):
            change = q[list(perm)] - q
            if (K @ change).any():
                continue
            if change.any():
                assert [v[j] for j in np.flatnonzero(change)] == [17, 19]
            taken = {v[i] for i, j in enumerate(perm) if x[v[j]]}
            occ = (ALL - set(v)) | taken
            if occ != ALL:
                changed.add(width)
                if not nx.is_connected(g.subgraph(occ - {19})):
                    exits.add(width)
    if x[32] == 4:
        assert min(changed) == min(exits) == 2
    else:
        assert min(changed) == 3 and not exits
    return min(changed)


def route(g, x, path):
    assert all(g.has_edge(u, v) for u, v in pairwise(path))
    walk = list(pairwise(path))
    steps = walk + walk[-2::-1]
    stock = x.copy()
    flux = {}
    for a, b in steps:
        k = min(a, b), max(a, b)
        z = swap_term(stock[a], stock[b])
        stock[a], stock[b] = z.left, z.right
        flux[k] = flux.get(k, 0) + (1 if a < b else -1) * z.flux
    expected = x.copy()
    i, j = path[0], path[-1]
    expected[i], expected[j] = x[j], x[i]
    assert stock == expected and not any(flux.values())
    return stock


def colour(g):
    assert {tuple(sorted((a, b))) for a, b in g.subgraph(TIPS).edges} == {
        (14, 15),
        (29, 31),
        (33, 35),
    }
    data = colour_arms()[0]

    def perm(i, j, w):
        a = list(w)
        a[i], a[j] = a[j], a[i]
        return tuple(a)

    for i, j in combinations(range(6), 2):
        total = sum(amp * data.get(perm(i, j, w), 0) for w, amp in data.items())
        assert total == (-48 if i // 2 == j // 2 else 0)
    return len(data)


def run(mounted=False):
    chart, c, _, d, _, sha = acquire.chart(1, mounted)
    poly, check = spectrum.polynomial(mounted)
    assert sha == check and spectrum.certify(poly) == [[2, 25, 25], [52]]
    C = c.toarray().astype(int)
    D = d.toarray().astype(int)
    g = nx.Graph(chart.seams)
    assert list(g[19]) == [17] and set(g[17]) == {14, 29, 19}
    assert all(set(g[u]) <= ALL for u in SITES)
    assert sum(C.any(axis=1)) == 101
    assert not C[chart.seams.index(PAIR)].any()
    tree = list(supports(g, D, C, chart.seams))
    rows = []
    for x in source(g):
        q = np.array([Q[i] for i in x])
        count = matching(chart.seams, C, q)
        width = connected(tree, g, x)
        bridge = swap_term(x[17], x[19]).flux
        work18 = bridge * (bridge - 2 * q[19])
        assert abs(work18) == 9
        path = [32, 35, 34] if width == 2 else [70, 32, 35, 34]
        after = route(g, x, path)
        more = [] if width == 2 else [34, 68]
        if more:
            after = route(g, after, more)
            assert route(g, x, path + [68]) == after
        core = {u for u in g if after[u] and u != 19}
        assert len(core) == 9 and not nx.is_connected(g.subgraph(core))
        # The endpoints can carry different colours at the same charge.
        marked = x.copy()
        marked[29] = 2
        assert route(g, marked, [14, 17, 29])[14] == 2
        rows.append(
            dict(
                lower=[i for i in SITES if x[i] == 5],
                matchings=count,
                bridge_work18=int(work18),
                occupancy_width=width,
                move=path,
                then=more,
            )
        )
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=sha,
        branches=rows,
        colour_words=colour(g),
        colour_path=[14, 17, 29],
    )


if __name__ == "__main__":
    print(json.dumps(run("--archive" in sys.argv), indent=2))
