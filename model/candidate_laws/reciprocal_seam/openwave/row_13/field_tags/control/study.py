"""Two unprotected controls on the same exterior bridge, with no delivery."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ....row_04.equal_visit import acquire
from ....row_12.production_current.measure import colour_arms
from ...released_field.complete_sphere import Meter


def candidates(g):
    """Fix 17–19. Roles i,17,z label the other centre, bridge and interior vacancy."""
    pairs = {u: [] for u in g}
    for u in g:
        for a, b in combinations(g[u], 2):
            for x, y, z in [(u, a, b), (a, u, b), (b, u, a)]:
                pairs[x].append(tuple(sorted((y, z))))
    for i in sorted(set(g) - {17, 19}):
        for z in sorted(set(g[i]) - {17, 19}):
            if g.has_edge(z, 17):
                continue
            roles = (i, 17, z)
            required = (set(g[i]) | set(g[17])) - set(roles) - {19}
            for p in product(*(pairs[r] for r in roles)):
                tips = set(sum(p, ()))
                if (
                    len(tips) < 6
                    or tips.intersection((*roles, 19))
                    or not required <= tips
                ):
                    continue
                core = tips | set(roles)
                exits = sorted(set(g[z]) - core - {19})
                if not exits or not nx.is_connected(g.subgraph(core)):
                    continue
                success = [
                    h
                    for h in exits
                    if not nx.is_connected(g.subgraph((core - {z}) | {h}))
                ]
                if not success:
                    continue
                # Stronger than knowing which weak stock is the probe:
                # even leaving any one of the four out gives one assignment.
                valid = [
                    w
                    for w in permutations((*roles, 19), 3)
                    if all(t in pairs[v] for t, v in zip(p, w, strict=True))
                ]
                if valid == [roles]:
                    yield roles, p, success[0]


def prices(g, D, m, roles, tips):
    x = np.zeros(80, object)
    x[list(roles[:2])] = -3
    x[list(tips)] = 1
    e = x @ m.exact @ D
    den = int(m.den)
    assert np.array_equal(D @ e, den * x)
    cost = F(int(e @ e), 18 * den**2)
    gap, a, b = min(
        (F(int(d * (d * den + 2 * e[j])), 18 * den), a, b)
        for j, (a, b) in enumerate(g)
        if (d := x[b] - x[a])
    )
    return cost, gap, [a, b], e


def verify(graph, D, edges, m, roles, pairs, dest):
    i, _, z = roles
    tips = sum(pairs, ())
    core = set(tips + roles)
    cost, gap, stroke, e = prices(edges, D, m, roles, tips)
    arms = colour_arms()[0]
    certain = []
    for a, b in combinations(range(6), 2):
        dt = 0
        for word, k in arms.items():
            w = list(word)
            w[a], w[b] = w[b], w[a]
            dt += k * arms.get(tuple(w), 0)
        assert dt in (0, -48)
        if dt == -48:
            certain.append((tips[a], tips[b]))
    assert tuple(certain) == pairs
    count = Counter()
    for word, sign in arms.items():
        x = [0] * 80
        x[i] = x[17] = 6
        for a, c in zip(tips, word, strict=True):
            x[a] = c
        edges_in = ((i, z), (17, 19))
        for order in permutations(edges_in):
            for terms in product(*(repair_terms(6, 0) for _ in order)):
                y = x.copy()
                weight = sign
                for j, ((a, b), term) in enumerate(zip(order, terms, strict=True)):
                    assert {
                        (u, v)
                        for u in (i, 17)
                        if y[u] == 6
                        for v in graph[u]
                        if y[v] == 0
                    } == set(order[j:])
                    assert term.flux in (0, 3)
                    y[a], y[b] = term.left, term.right
                    weight *= int(2 * term.amplitude)
                assert 6 not in y and abs(weight) == 1
                key = "".join("L" if y[u] == 5 else "U" for u in (i, 17))
                count[key] += 1
                if key == "LL":
                    assert weight == sign and all(t.flux == 0 for t in terms)
                    assert np.array_equal(
                        D @ e, np.array([Q[h] for h in y], object) * m.den
                    )
                    assert y[z] == 4 and y[dest] == 0
                    move = swap_term(y[z], y[dest])
                    assert (move.left, move.right, move.flux) == (0, 4, 0)
                    y[z], y[dest] = move.left, move.right
                    assert np.array_equal(
                        D @ e, np.array([Q[h] for h in y], object) * m.den
                    )
    assert count == dict.fromkeys(("LL", "LU", "UL", "UU"), 384)
    split = sorted(
        sorted(t)
        for t in nx.connected_components(graph.subgraph((core - {z}) | {dest}))
    )
    assert len(split) > 1
    return dict(
        groups=[[u, *p] for u, p in zip(roles, pairs, strict=True)],
        openings=[[i, z], [17, 19]],
        probe=19,
        probability="1/4",
        work=float(cost),
        first_unequal=float(gap),
        first_contact=stroke,
        escape=[z, dest],
        change=0,
        split=split,
    )


def run(mounted=False):
    chart, _, _, div, _, _ = acquire.chart(1, mounted)
    g = nx.Graph(chart.seams)
    assert set(g[19]) == {17} and nx.triangles(g) == dict.fromkeys(g, 0)
    D = div.toarray().astype(int).astype(object)
    meter = Meter(g)
    seed = {33, 35, 14, 15, 29, 31}
    base = {32, 17} | seed
    rows = []
    for roles, p, dest in candidates(g):
        tips = sum(p, ())
        occupied = set(tips) | set(roles[:2])
        changes = (
            len(occupied | base)
            - len(seed.intersection(tips))
            - len(set(roles[:2]) & {32, 17})
        )
        gap = prices(chart.seams, D, meter, roles, tips)[1]
        rows.append((changes, gap, roles, p, dest))
    rows.sort()
    assert len(rows) == 92 and rows[0][0] == 2 < rows[1][0]
    guarded = [v for v in rows if v[1] > 0]
    assert len(guarded) == 1 and guarded[0][0] == 3

    def select(row):
        return dict(changed=row[0], **verify(g, D, chart.seams, meter, *row[2:]))

    return dict(
        controls=len(rows),
        positive_first=len(guarded),
        nearest=select(rows[0]),
        positive=select(guarded[0]),
    )


if __name__ == "__main__":
    import sys

    print(run("--archive" in sys.argv))
