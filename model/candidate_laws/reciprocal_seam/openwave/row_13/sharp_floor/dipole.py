"""Exact work comparison with the independently calibrated OW23 dipole."""

from itertools import combinations, permutations
from collections import Counter
import numpy as np


def resistance(g, m, table, dist):
    h = m.exact
    r, a, b = min(
        (int(h[i, i] + h[j, j] - 2 * h[i, j]), i, j)
        for i, j in combinations(range(80), 2)
    )
    assert 3 * r < 2 * m.den
    maxima = Counter()
    centres = [i for i in g if g.degree[i] == 3]
    for i, j in permutations(centres, 2):
        assert all(
            dist[u, v] == 2 and set(g[u]) & set(g[v]) == {i}
            for u, v in combinations(g[i], 2)
        )
        if dist[i, j] != 3:
            continue
        match = [
            sorted(dist[u, v] for u, v in zip(g[i], p, strict=True))
            for p in permutations(g[j])
        ]
        maxima[int(min(z[-1] for z in match if z[0] == 1))] += 1
    assert min(maxima) > 2
    tests = []
    for name, j, k in [("neutral", 1, 1), ("positive", 0, 0), ("positive", 0, 1)]:
        w = table[name][j]["components"][k]
        q = np.zeros(80, dtype=int)
        weak = (-3, -3, 0) if name == "neutral" else (0, 0, -3)
        for (x, y, z), v in zip(w["groups_weak_first"], weak, strict=True):
            q[[x, y, z]] = [v, 1, 1]
        if name == "positive":
            q[w["probe"]] = -3
        t = q.copy()
        for i in np.flatnonzero(q == -3):
            t[i] += g.degree[i]
            for j2 in g[i]:
                t[j2] -= 1
        assert set(np.flatnonzero(t)) == {a, b} and abs(t[a]) == 1
        assert 6 * m.den + r == int(w["numerator"])
        tests.append([int(t[a]), int(t[b])])
    return {
        "pairs": 3160,
        "sites": [a, b],
        "raw_divergences": tests,
        "numerator": str(r),
        "denominator": str(m.den),
        "excess": r / (18 * m.den),
        "positive_tip_distances": dict(sorted(maxima.items())),
    }


def visitor(g, m, table):
    """One unchanged local comparison on fresh balanced copies of four minima."""
    out = []
    assert g.has_edge(77, 79)
    for name in ["neutral", "positive"]:
        for witness in table[name][0]["components"][:2]:
            occ = {witness["probe"]} | set(sum(witness["groups_weak_first"], []))
            assert not occ & {19, 45, 71, 77, 79}
            q = np.zeros(80, int)
            q[[77, 19, 45, 71]] = [1, 1, 1, -3]
            weak = (-3, -3, 0) if name == "neutral" else (0, 0, -3)
            for (x, y, z), v in zip(witness["groups_weak_first"], weak, strict=True):
                q[[x, y, z]] = [v, 1, 1]
            if name == "positive":
                q[witness["probe"]] = -3
            out.append(int(m.den - 2 * (m.exact[77] - m.exact[79]) @ q))
    assert out[1] == out[2] == out[3] > out[0]
    return {
        "colours": [77, 19, 45],
        "lower": 71,
        "move": [77, 79],
        "numerators": list(map(str, out)),
        "bills": [x / (18 * m.den) for x in out],
    }
