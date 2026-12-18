"""Make one -3 relative charge in a neutral line by measured transfers."""

from functools import cache
from itertools import pairwise
from math import hypot, pi, prod, sin

import networkx as nx
import numpy as np

from .. import line, source

SIZES = {"world": (8, 12), "sphere": (12, 40, 48, 72, 80)}
Q = source.law.Q


def geodesic(graph):
    """Minimize missing even outlets on a shortest path, then use address order."""
    d = nx.single_source_shortest_path_length(graph, 3584)
    best = {3584: (0, (3584,))}
    for i, h in sorted((i, h) for h, i in d.items() if i):
        cost, path = min(best[j] for j in graph[h] if d[j] < i)
        best[h] = cost + int(i % 2 == 0 and graph.degree(h) < 3), path + (h,)
    cost, path = best[492]
    assert cost == 0 and len(path) == 80
    return list(path)


@cache
def route(name):
    if name == "world":
        homes = line.register()["world"]["homes"][::-1]
        edges, _ = source.local()
        g = nx.Graph((i, j) for i in edges for j in edges[i] if j in edges)
        ranks = {frozenset((i, j)): edges[i][j][0] for i, j in g.edges}
        assert all(edges[i][j] == (edges[j][i][0], -edges[j][i][1]) for i, j in g.edges)
        aux = [1600534000+x for x in (775, 773, 762)]
        clock = [1600534769, 1600534746]
    elif name == "sphere":
        g, ranks = line.v.sphere(4)
        homes = geodesic(g)
        aux = [3328, 3331]
        clock = [3586, 3598]
    else:
        raise ValueError(name)
    n = len(homes)
    take = [*range(2, n, 2), n-1]
    drains = [min(set(g[homes[i]]) - set(homes)) for i in take]
    names = homes + drains + aux + clock
    assert len(set(names)) == len(names)
    chain = [0, *range(n+len(drains), len(names)-2)]
    links = [*pairwise(range(n)), *zip(take, range(n, n+len(drains)), strict=True),
             *pairwise(chain), (1, len(names)-2), (len(names)-2, len(names)-1)]

    def priority(edge):
        return ranks[frozenset(names[i] for i in edge)]

    ordered = sorted(links, key=priority)
    for k, edge in enumerate(ordered):
        assert all(priority(e) != priority(edge) for e in ordered[:k] if set(e) & set(edge))
    return names, n, chain, ordered, list(map(priority, ordered))


def plan(name, start=0):
    names, n, chain, edges, ranks = route(name)
    tag, mate = chain[-2:]
    assert edges.index((tag, mate)) < edges.index((chain[-3], tag))
    assert 0 <= start < n
    stock = [4]*len(names)
    stock[tag], stock[mate], stock[-2] = 0, 6, 1
    stock[0] = 1
    for i in range(1, n-1, 2):
        stock[i] = 1
    visits = [[i, j, -3 if (i, j) == (tag, mate) else 0, 1, 1] for i, j in edges]
    index = [edges.index((i, i+1)) for i in range(n-1)]
    moves = []
    for i in range(2, n, 2):
        moves.append([index[i-1], i, 1])
        sink = n+i//2-1
        moves.append([edges.index((i, sink)), sink, 1])
    moves.extend([k, i+1, 1] for i, k in enumerate(index))
    sink = n+n//2-1
    moves.append([edges.index((n-1, sink)), sink, 1])
    for i, j in reversed(list(pairwise(chain[:-1]))):
        moves.append([edges.index((i, j)), i, -3])
    moves.extend([index[i], i+1, -3] for i in range(start))
    return dict(homes=names, stock=stock, visits=visits, moves=moves, indices=index,
                sealed=ranks, start=start)


def expected(data):
    word = data["stock"].copy()
    fields, weights = [], []
    for i, j, flux, a, b in data["visits"]:
        outputs = source.law.write(word[i], word[j], 0)
        kept = [v for v in outputs if (v.flux, source.law.LOADS[v.left],
                source.law.LOADS[v.right]) == (flux, a, b)]
        assert len({(v.left, v.right) for v in kept}) == 1
        word[i], word[j] = kept[0].left, kept[0].right
        fields.append(flux)
        weights.append(sum(abs(v.amplitude)**2 for v in kept))
    for k, dest, charge in data["moves"]:
        i, j = data["visits"][k][:2]
        assert Q[word[dest]] == 0 and Q[word[i+j-dest]] == charge
        change = Q[word[j]] - Q[word[i]]
        half = ((fields[k]+change)**2 - fields[k]**2)/216
        w = hypot(pi/4, half)
        weights.append((pi/4*sin(2*w)/w)**2)
        word[i], word[j] = word[j], word[i]
        fields[k] += change
    return dict(fields=fields, word=word, weights=weights)


def prepare(root=None):
    labels = [(name, start) for name in SIZES for start in (0, 3)]
    plans = [plan(*item) for item in labels]
    runs = line.run(root, {"transfers": plans}) if root else map(expected, plans)
    out = {}
    for (name, start), p, run in zip(labels, plans, runs, strict=True):
        check = expected(p)
        assert run["word"] == check["word"] and run["fields"] == check["fields"]
        np.testing.assert_allclose(run["weights"], check["weights"], atol=1e-13, rtol=0)
        n = len(p["indices"])+1
        assert run["word"][:n] == [5 if i == start else 4 for i in range(n)]
        assert run["word"][-2:] == [1, 4]
        assert all(run["fields"][k] == 0 for k, (i, j, *_) in enumerate(p["visits"])
                   if j >= len(run["word"])-2)
        fields = [run["fields"][k] for k in p["indices"]]
        assert fields == [-1-i%2+3*int(i < start) for i in range(n-1)]
        out[name+str(start)] = dict(fields=fields, success=round(prod(run["weights"]), 10),
                                    weights=[round(x, 11) for x in run["weights"]])
    return out


def entry(name, n, mode="unit"):
    _, _, _, _, ranks = route(name)
    assert n in SIZES[name]
    seq = plan(name)["indices"][:n-1]
    tag, background, price = {"unit": (5, 4, [-1, -2]), "steep": (5, 4, [0, -3]),
                              "bare": (5, 4, [0]), "neutral": (4, 0, [0])}[mode]
    return dict(tag=tag, background=background, initial=(price*n)[:n-1],
                order=sorted(range(n-1), key=lambda k: ranks[seq[k]]))
