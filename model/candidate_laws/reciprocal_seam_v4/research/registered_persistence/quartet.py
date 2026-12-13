"""Unfiltered spatial comparison on the first two enrolled shells around observer 0."""

from itertools import combinations, permutations
import json
from math import factorial, sqrt

import networkx as nx
import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...source import RUNS, SEED, native_inputs
from ..free_records.box import cli
from ..free_records.release import graph
from .read import COUNTS


def source(mounted=False):
    receipt, net = graph(mounted)
    shell = net.subgraph(nx.single_source_shortest_path_length(net, 0, cutoff=2))
    assert nx.is_tree(shell) and len(shell) == 8 and nx.diameter(shell) == 4
    row = next(
        r
        for r in json.loads((RUNS / "manifest.json").read_bytes())["runs"]
        if r["level"] == 1 and r["seed"] == SEED
    )
    with np.load(RUNS / row["archive"], allow_pickle=False) as data:
        raw = data["primary_rows"]
        ports, _ = native_inputs(data["neighbors"], data["reverse"], raw)
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    ranks = [{j: int(depth[i, k]) for k, j in p} for i, p in enumerate(ports)]
    ordered = []
    for i, j in shell.edges:
        assert ranks[i][j] == ranks[j][i] > 0
        ordered.append((ranks[i][j], min(i, j), max(i, j)))
    ordered.sort()
    assert len(set(x[0] for x in ordered)) == len(ordered)
    edges = [(i, j) for _, i, j in ordered]
    tags = {**dict.fromkeys(shell, 0), 0: 5, 16: 1, 3: 2, 4: 3}
    s = Sector(edges, tags, [-int(i == 0) for i, _ in edges])
    assert not any(s.exterior) and len(s.words) == 1680
    return receipt, ordered, s


def contact(s, k, rate=RATE):
    """Exponentiate each unordered two-word block, paying only this link here."""
    dest = s.swaps[k]
    d = np.asarray(s.fluxes)[:, k] ** 2 / PHASE_DENOMINATOR
    mid = (d + d[dest]) / 2
    shift = d - mid
    w = np.hypot(rate, shift)
    f = np.sinc(w / np.pi)
    phase = np.exp(-1j * (mid + rate))
    return phase * (np.cos(w) - 1j * shift * f), phase * 1j * rate * f, dest


def step(s, vectors, active, ops):
    """One registered layer, and the same electric prices followed by full swaps."""
    v, whole = vectors
    whole = whole * np.exp(-1j * s.electric)
    for k in active:
        stay, move, dest = ops[k]
        v = stay * v + move * v[dest]
        whole = whole[dest]
    idle = sorted(set(range(len(s.edges))).difference(active))
    cost = np.sum(np.asarray(s.fluxes)[:, idle] ** 2, axis=1) / PHASE_DENOMINATOR
    return v * np.exp(-1j * cost), whole


def instrument(s):
    addresses = np.array(s.owners)
    dist = dict(nx.all_pairs_shortest_path_length(nx.Graph(s.edges)))
    home, diameter, groups, signs = [], [], {}, []
    for i, w in enumerate(s.words):
        occupied = tuple(int(a) for a in addresses[np.asarray(w) != 0])
        home.append(set(occupied) == {0, 3, 4, 16})
        diameter.append(max(dist[a][b] for a, b in combinations(occupied, 2)))
        colours = tuple(t for t in w if t in (1, 2, 3))
        signs.append((-1) ** sum(x > y for x, y in combinations(colours, 2)))
        key = (occupied, w.index(5), s.fluxes[i])
        groups.setdefault(key, {})[colours] = i
    orders = list(permutations((1, 2, 3)))
    idx = np.array([[g[c] for c in orders] for g in groups.values()])
    sign = np.array(signs) / sqrt(factorial(3))
    launch = np.zeros(len(s.words), complex)
    (initial,) = idx[np.any(idx == 0, axis=1)]
    launch[initial] = sign[initial]

    def terminal(v):
        p = abs(v) ** 2
        signed = abs((v * sign)[idx].sum(axis=1)) ** 2
        np.testing.assert_allclose(p.sum(), 1, atol=2e-11, rtol=0)
        np.testing.assert_allclose(signed, p[idx].sum(axis=1), atol=2e-11, rtol=0)
        return dict(
            initial_set=float(p[home].sum()),
            sign=float(signed.sum()),
            diameter_2_3_4=np.bincount(diameter, p, minlength=5)[2:].tolist(),
        )

    return launch, terminal


def read(mounted=False):
    receipt, ordered, s = source(mounted)
    launch, measure = instrument(s)
    ops = [contact(s, k) for k in range(len(s.edges))]
    vectors = launch, launch
    rows = []
    changes = []
    cumulative = 0.0
    first = s.work(launch, s.layers[0])["total"]
    for n in range(max(COUNTS) + 1):
        active = s.layers[n % len(s.layers)]
        after = s.work(vectors[0], active)
        before = s.work(vectors[0], s.layers[(n - 1) % len(s.layers)]) if n else after
        cumulative += after["exchange"] - before["exchange"]
        changes.append(cumulative)
        np.testing.assert_allclose(
            after["total"], first + cumulative, atol=2e-11, rtol=0
        )
        if n in COUNTS:
            rows.append(
                dict(
                    count=n,
                    registered=measure(vectors[0]),
                    whole=measure(vectors[1]),
                    switch=dict(
                        old_signs=before["swap_means"],
                        new_signs=after["swap_means"],
                        field=after["field"],
                        next_total=after["total"],
                        cumulative=cumulative,
                    ),
                )
            )
        if n < max(COUNTS):
            vectors = step(s, vectors, s.layers[n % len(s.layers)], ops)
    return dict(
        source=receipt,
        priority_and_ends=[list(x) for x in ordered],
        owners=list(s.owners),
        first_word=list(s.initial),
        first_flux=list(s.fluxes[0]),
        columns=len(s.words),
        layers=[list(m) for m in s.layers],
        comparisons=rows,
        cumulative_extrema=dict(
            minimum=min(changes),
            minimum_at=changes.index(min(changes)),
            maximum=max(changes),
            maximum_at=changes.index(max(changes)),
            through=len(changes) - 1,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
