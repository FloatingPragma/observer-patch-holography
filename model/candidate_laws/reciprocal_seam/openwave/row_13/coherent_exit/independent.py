"""Independent clique enumeration and direct spectra. No imports from the producer."""

from pathlib import Path
import numpy as np
import networkx as nx
import sympy as sp
from itertools import permutations, combinations
from collections import defaultdict, Counter
import json

root = Path(__file__).resolve().parents[1]
r = json.loads((root / "unconditional_breakup/receipt.json").read_text())
save = json.loads((root / "coherent_exit/receipt.json").read_text())
with np.load(root.parents[1] / "runs/level1-seed2026120113.npz") as fp:
    g = nx.Graph()
    for a, (row, mask) in enumerate(zip(fp["neighbors"], fp["primary_rows"][:, 7])):
        for j, b in enumerate(row):
            if b > a and mask & (1 << j):
                if not fp["primary_rows"][b, 7] & (
                    1 << list(fp["neighbors"][b]).index(a)
                ):
                    continue
                g.add_edge(a, int(b))
assert len(g.edges) == 105
L = sp.Matrix(nx.laplacian_matrix(g, nodelist=range(80)).toarray())
# Add the all-ones matrix to invert on the neutral sector.
inv = (L + sp.ones(80, 80)).inv(method="DM")
# Canonical representatives of all partitions into triples.
groupings = [
    a
    for a in permutations(range(9))
    if a[0] < a[3] < a[6] and all(a[k] < a[k + 1] < a[k + 2] for k in (0, 3, 6))
]
assert len(groupings) == 280
for name, cc in [("neutral", 50000000), ("positive", 20000000)]:
    b = r[name]
    source = b["sites"]
    raw = [tuple(row["q"]) for row in b["rows"]]
    assert len(set(raw)) == 81
    for q in raw:
        assert q.count(-3) == 2 and q.count(0) == 2 and q.count(1) == 6
        assert all(q[k : k + 3].count(1) == 2 for k in (0, 3, 6))
        assert q[-1] == (0 if name == "neutral" else -3)
    adj = np.zeros((81, 81))
    for j, q in enumerate(raw):
        for a, b0 in combinations(range(9), 2):
            new = list(q)
            new[a], new[b0] = new[b0], new[a]
            if tuple(new) != q and tuple(new) in raw:
                adj[j, raw.index(tuple(new))] = 1
    assert np.all(adj.sum(axis=0) == 8)
    possible = defaultdict(list)
    for k, a in enumerate(groupings):
        rev = np.argsort(a)
        for j, q in enumerate(raw):
            possible[tuple(q[i] for i in rev)].append((k, 1 << j))
    edges = [e for e in g.edges if set(source).intersection(e)]
    # Every clique is one simultaneous booking. Include nonmaximal cliques.
    table = nx.Graph()
    table.add_nodes_from(edges)
    table.add_edges_from(
        (e, f) for e, f in combinations(edges, 2) if set(e).isdisjoint(f)
    )
    qq = sp.zeros(80, 81)
    for j, q in enumerate(raw):
        for slot, c in zip(source, q):
            qq[slot, j] = c
    p = inv * qq
    assert L * p == qq
    radius = sp.Rational(b["residual_radius"])
    cost = {}
    for a, c in edges:
        values = []
        for j in range(81):
            dx = qq[c, j] - qq[a, j]
            value = (
                (dx + p[a, j] - p[c, j]) ** 2
                - (p[a, j] - p[c, j]) ** 2
                - 2 * abs(dx) * radius
            ) / 18
            values.append(int(sp.floor(value * 10**9)))
        cost[a, c] = np.array(values)
    # Fixed and larger price caps. Unions keep all indistinguishable endings.
    S = [defaultdict(set), defaultdict(set)]
    counters = [0, 0]
    for clique in nx.enumerate_all_cliques(table):
        dst = source[:]
        for e in clique:
            for i, x in enumerate(source):
                if x in e:
                    dst[i] = sum(e) - x
        if nx.is_connected(g.subgraph(dst[:9])):
            continue
        counters[int(dst[-1] != source[-1])] += 1
        key = tuple(sorted(dst[:9])) + (dst[-1],)
        order = [dst.index(t) for t in key[:9]]
        tot = sum(cost[e] for e in clique)
        for j in np.flatnonzero(tot <= cc):
            end = tuple(raw[j][i] for i in order)
            S[1][key].add(end)
            if tot[j] <= 1000:
                S[0][key].add(end)
    assert (
        counters[0] == save[name]["pinned"]["split_matchings"]
        and sum(counters) == save[name]["mobile"]["split_matchings"]
    )
    for kk, sc in enumerate(S):
        graphs = set()
        for dst, configs in sc.items():
            inblock = defaultdict(int)
            for u in configs:
                for k, bit in possible[u]:
                    inblock[k] |= bit
            graphs.update(inblock.values())
        found = save[name]["any_regrouping_including_mobile"][kk]
        assert len(graphs) == found["distinct_nonempty_supports"]
        maxeig = 0
        for mask in graphs:
            subset = [i for i in range(81) if (mask >> i) & 1]
            A = adj[np.ix_(subset, subset)]
            maxeig = max(maxeig, np.linalg.eigvalsh(A)[-1])
        assert maxeig < float(sp.Rational(found["score_upper"]))
        print(name, counters, len(sc), len(graphs), maxeig, flush=True)
    for mode in ("pinned", "mobile"):
        counts = defaultdict(Counter)
        for j, row in enumerate(b["rows"]):
            if "steps" not in row[mode]:
                continue
            dst = source[:]
            for e in row[mode]["steps"]:
                dst = [sum(e) - x if x in e else x for x in dst]
            core = sum(sorted(tuple(sorted(dst[k : k + 3])) for k in (0, 3, 6)), ())
            idx = raw.index(tuple(raw[j][dst.index(x)] for x in core) + (raw[j][-1],))
            counts[core + (dst[-1],)][idx] += 1
        num = 0
        peak = 0
        for c in counts.values():
            A = adj[np.ix_(list(c), list(c))]
            peak = max(peak, np.linalg.eigvalsh(A)[-1])
            num += A.sum(axis=0) @ list(c.values())
        prior = save[name][mode]["prior_routes"]
        print(name, mode, peak, num, flush=True)
        assert abs(peak) <= 6.000001 and num == prior["mixture_AMGM_numerator"]
        assert (
            max(max(c.values()) for c in counts.values()) == 2
            and sum(map(len, counts.values())) == prior["outputs"]
        )
