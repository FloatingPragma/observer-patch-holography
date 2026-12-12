"""Finite exposures of the six-site tag. All final locations and field exits count."""

from collections import defaultdict
from math import factorial, sqrt
import numpy as np
import networkx as nx

from ..boundary import TAGS, KAPPA, HEIGHT
from ..sphere import history


def surveyed(s):
    """Develop the first sector and its two neighbours around the apex.

    In the half-plane forward of the apex each point lies in one of
    these three sectors. Clip behind the apex to zero. Distances are
    chart-only and independent of charges and of all packet readings.
    """
    p, q, r = s.poles

    def distance(j):
        return nx.single_source_shortest_path_length(s.dual, j)

    pent = [f for f in s.dual if s.dual.degree(f) == 5 and s.dp[f] == s.k]
    dq, dr = distance(q), distance(r)
    (left,) = [f for f in pent if dq[f] == s.k and f != r]
    (right,) = [f for f in pent if dr[f] == s.k and f != q]
    heights = {f: s.dp[f] for f in s.tri}
    for base, outer in [(dq, distance(left)), (dr, distance(right))]:
        for f, n in s.dp.items():
            if n + base[f] + outer[f] == 2 * s.k:
                y = (n + outer[f] - base[f]) // 2
                assert 2 * y == n + outer[f] - base[f] and 0 <= y <= s.k
                if f in heights:
                    assert heights[f] == y
                heights[f] = y
    assert heights[p] == 0
    return {i: sum(heights.get(f, 0) for f in faces) for i, faces in s.faces.items()}


def release(s, vac, row, t=1 / 32, order=7):
    # On a whole sphere with a trivalent neighbourhood, the material
    # diagonal is common to all histories in the calculation.
    remote = (3583, 3582, 3579)
    assert s.level == 4
    y = surveyed(s)
    for v in row["packet"]:
        assert 3 * y[v] == sum(y[w] for w in vac.graph[v])
    assert sum(y[v] for v in row["packet"]) == 18 * row["depth"]
    amplitudes = defaultdict(lambda: defaultdict(complex))
    active = {(v, ()): 1 / sqrt(6) for v in row["packet"]}
    for j in range(order + 1):
        new = defaultdict(complex)
        for (v, P), z in active.items():
            assert vac.graph.degree(v) == 3 and v not in remote
            assert not set(vac.graph[v]).intersection(remote)
            amplitudes[v][P] += z
            if j < order:
                for w in vac.graph[v]:
                    new[w, history(P, v, w)] += z * 0.5j * t / (j + 1)
        active = new

    bins = {q: defaultdict(float) for q in TAGS}
    raw = {q: 0.0 for q in TAGS}
    for v, branches in amplitudes.items():
        graph = 3 * row["depth"] - sum(s.dp[f] for f in s.faces[v])
        delta = 3 * row["depth"] - y[v]
        x = np.zeros((len(branches), vac.modes.shape[1]))
        for j, P in enumerate(branches):
            for (a, b), m in P:
                x[j] += m * vac.kick(a, b)
        M = x @ x.T
        signs = np.diag(M)
        cost = signs[:, None] + signs - 2 * M
        a = np.array(list(branches.values()))
        for q in TAGS:
            p = np.vdot(a, np.exp(-q * q * cost / (4 * KAPPA)) @ a)
            assert abs(p.imag) < 1e-13 and p.real >= -1e-14
            bins[q][delta] += float(p.real)
            raw[q] += graph * float(p.real)

    norm = (1.5 * t) ** (order + 1) / factorial(order + 1)
    result = {}
    for q, bank in bins.items():
        assert abs(sum(bank.values()) - 1) < 2e-14 + (2 + norm) * norm
        dx = HEIGHT * sum(d * p for d, p in bank.items()) / 3
        result[str(q)] = dict(
            probabilities={str(d): p for d, p in sorted(bank.items())},
            inward=dx,
            graph_inward=raw[q] * HEIGHT / 3,
            acceleration=2 * dx / t**2,
            initial=row["tags"][str(q)]["inward"],
        )
    return dict(
        face=row["face"],
        exposure=t,
        order=order,
        terms=sum(map(len, amplitudes.values())),
        shift_truncation=3 * HEIGHT * s.k * (2 + norm) * norm,
        readings=result,
    )
