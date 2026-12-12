"""A split placement where a support ceiling cannot resolve seven."""

import json
from fractions import Fraction as F

import networkx as nx

from ..pairs import CAP, HERE, UNIT, Calendar, change, possible
from ..routes import Meter, adjacency, regroup_index, require, sharp_words, source
from .calc import routes


def weights(n):
    lines = json.loads((HERE / "lines.json").read_bytes())
    out = []
    scale = 10**11
    for ev, *_ in lines:
        x = 18 * scale - ev
        y = 18 * scale
        a, b = scale, scale * x // y
        for k in range(1, n):
            a, b = b, (2 * x * b) // y - a
        out.append(b)
    eps = 200 * n + n * (n + 1) // 2
    return out, eps


def evaluate(n):
    d, g = source()
    m = Meter(g)
    c = Calendar(g, m)
    target = (6, 7, 10, 11, 20, 36, 37, 39, 79, 9)
    r = d["positive"]
    words = list(sharp_words(1))
    maps = regroup_index(words)
    graph = adjacency(words)
    h = {z: q for q, entries in maps.items() for k, z in entries if k == 20}
    capacities = []
    mids = []
    pulse_index = {e: k for k, e in enumerate(c.edges)}
    masks = {e: (1 << e[0]) + (1 << e[1]) for e in c.edges}
    for j, word in enumerate(words):
        q = dict(zip(r["sites"], word))
        pots = [sum(int(m.exact[a, t]) * v for a, v in q.items()) for t in g]

        def upper(e, d):
            grad = F(pots[e[0]] - pots[e[1]], m.den)
            v = (
                UNIT
                * (d * d + 2 * d * grad + 2 * abs(d) * F(r["residual_radius"]))
                / 18
            )
            return -((-v) // 1)

        def candidate(occ, probe):
            for e in c.edges:
                a, b = e
                if a not in occ and b not in occ:
                    continue
                if probe not in e and occ.get(a) == occ.get(b):
                    continue
                yield e, occ.get(b, 0) - occ.get(a, 0)

        first = [(upper(e, dx), e, masks[e]) for e, dx in candidate(q, 9)]
        for cost, moves in possible(first, CAP):
            new, p = change(q, moves, 9)
            pulse = tuple(
                (pulse_index[a, b], q.get(b, 0) - q.get(a, 0))
                for a, b in moves
                if q.get(b, 0) != q.get(a, 0)
            )
            band, err = c.band(pulse, None)
            rows = []
            for e, dx in candidate(new, p):
                a, b = e
                offset, v = band[pulse_index[e]]
                mid = 9 * upper(e, dx) + dx * offset + abs(dx) * err + max(0, dx)
                rows.append([a, b, mid, *[dx * t for t in v]])
            key = [
                3 * a + (0, 1, -3).index(new[a]) for a in sorted(set(new) - {p}) + [p]
            ]
            capacities.append((j, 9 * (CAP - cost), key, rows))
            mids.append(moves)
    values, eps = weights(n)
    evidence = {}

    def keep(i, step, path, row):
        cost = row[0] * 10**11 + sum(
            z * a + abs(z) * eps for z, a in zip(row[1:], values)
        )
        if cost <= 0:
            launch = capacities[step][0]
            evidence.setdefault(i, (i, launch, mids[step], path))

    routes(capacities, target, h, keep)
    possible_words = sorted(evidence)
    V = dict.fromkeys(possible_words, 1)
    for _ in range(10):
        V = {i: v + sum(V.get(j, 0) for j in graph[i]) for i, v in V.items()}
    score = F(
        sum(v * sum(V.get(j, 0) for j in graph[i]) for i, v in V.items()),
        sum(v * v for v in V.values()),
    )
    require(score > F(70115, 10000) and len(V) == 63, "support floor")
    require(not nx.is_connected(g.subgraph(target[:9])), "no split")
    return dict(
        wait=n,
        placement=target,
        partition=20,
        assignments=sorted(evidence.values()),
        rayleigh=str(score),
    )
