"""Recheck both neutral minima without rounding or the triangle cutoffs."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path

import networkx as nx
import sympy as sp

from ..released_field.complete_sphere import MANIFESTS, enrollment, require

HERE = Path(__file__).resolve().parent


def resistances(g):
    # Pin the last owner, instead of the first, and verify the inverse directly.
    L = sp.Matrix(nx.laplacian_matrix(g, nodelist=range(len(g))).toarray())
    H = L[:-1, :-1].inv()
    require(L[:-1, :-1] * H == sp.eye(len(g) - 1), "Second reference potential")
    d = lcm(*(int(v.q) for v in H))
    G = [[0] * len(g) for _ in g]
    for i, j in combinations(range(len(g)), 2):
        v = H[i, i] + (H[j, j] - 2 * H[i, j] if j < len(g) - 1 else 0)
        require((v * d).is_Integer and v > 0, "Integer scaling")
        G[i][j] = G[j][i] = int(v * d)
    return G, d


def verify(g, R, d, read, equal):
    inner = sorted(
        (R[a][b] + R[a][c] + R[b][c], (a, b, c)) for a, b, c in combinations(g, 3)
    )
    least = inner[0][0]
    h = min(v for row in R for v in row if v) * 9
    u, v, z = (9, 9, 162) if equal else (2, 8, 108)
    target = [F(read["minimum_work"]), F(read["source_work"])]
    limit = int(max(target) * z * d)
    winners = [None, None]
    nroot = npair = nfull = 0
    for a, A in inner:
        first = a if equal else least
        limitA = limit - u * a
        if 2 * v * first + (2 + equal) * h > limitA:
            break
        x = [sum(R[i][j] for i in A) if j not in A else limit + 1 for j in g]
        reach = sorted(x)[:6]
        # Six distinct additional addresses and at least two eligible triple prices.
        if sum(reach) + 2 * v * first + equal * h > limitA:
            continue
        nroot += 1
        lower = sum(reach[:3])
        singles = []
        for b, B in inner:
            if v * (b + first) + 2 * lower + equal * h > limitA:
                break
            if b < first:
                continue
            y = v * b + sum(x[j] for j in B)
            if y + v * first + lower + equal * h <= limitA:
                singles.append((y, B))
        for (y, B), (s, C) in combinations(singles, 2):
            if y + s + equal * h > limitA or not set(B).isdisjoint(C):
                continue
            npair += 1
            total = u * a + y + s + equal * sum(R[i][j] for i in B for j in C)
            if total <= limit:
                nfull += 1
                k = int(nx.is_connected(g.subgraph(A + B + C)))
                cost = F(total, d * z)
                if winners[k] is None or winners[k] > cost:
                    winners[k] = cost
    require(winners == target, "Different minimum")
    return nroot, npair, nfull


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    args = p.parse_args()
    graph = enrollment(args.archive)
    data = json.loads((HERE / "readings.json").read_bytes())
    require(data["level1_manifest_sha256"] == MANIFESTS["level1"], "Wrong graph")
    resistance, den = resistances(graph)
    for key in ("equal", "even"):
        print(
            key, verify(graph, resistance, den, data[key], key == "equal"), flush=True
        )
