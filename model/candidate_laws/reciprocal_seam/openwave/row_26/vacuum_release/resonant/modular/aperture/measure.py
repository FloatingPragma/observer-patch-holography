"""Local periodic readers on each of two charge transfers of the resonant ring."""

import argparse
from itertools import permutations
import json
from math import log, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from .......electric import CHARGE_THIRDS, swap_term
from ......receipts import matches
from ......row_27.pentagon_light.atlas import rim
from ......row_27.pentagon_light.measure import receipt
from ....sphere import Survey, Vacuum, KAPPA
from ...shell import RING, require, sources
from .lift import certificate

HERE = Path(__file__).resolve().parent
SHOTS = 2**42
SEED = 64712
EDGES = {1: (0, 1024), 4: (512, 768)}
# 2 * (33*32/2 Gram entries + 2*33 signs + 1 copied input)
BANKS = 1190
ERROR = 2 * sqrt(log(2 * BANKS / 0.01) / (2 * SHOTS)) + 2e-12


def permutation(g, u, v):
    """Exchange two sites, restoring every intermediate stock."""
    path = nx.shortest_path(g, u, v)
    walk = list(zip(path, path[1:]))
    return walk + walk[-2::-1]


def tour(s, graph, a, f):
    """Clear the face, bring endpoint a, wind its label, undo staging."""
    loop = list(rim(s, f))
    sites = {u for u, _ in loop}
    forward = []
    free = sorted(set(graph) - sites - set(RING))
    for u in sorted((sites & set(RING)) - {a}):
        v = min(free, key=lambda z: (nx.shortest_path_length(graph, u, z), z))
        free.remove(v)
        forward += permutation(graph, u, v)
    if a not in sites:
        forward += permutation(graph, a, min(sites))
    else:
        j = next(j for j, (u, v) in enumerate(loop) if u == a)
        loop = loop[j:] + loop[:j]
    return forward + loop + [(v, u) for u, v in reversed(forward)]


def check_tours(s, selected, edge):
    support = {u for f in selected for u, v in rim(s, f)}
    graph = nx.Graph(s.full.seams).subgraph(support)
    a, b = edge
    base = next(sources())
    # Include vacant stock 0 in the comparison.
    base[0] = 0
    paths = [tour(s, graph, a, f) for f in selected]
    for perm in permutations((1, 2, 3)):
        colour = (0, *perm, 4, 5)
        orig = {u: colour[base.get(u, 0)] for u in graph}
        other = orig.copy()
        other[a], other[b] = orig[b], orig[a]
        for arm in [orig, other]:
            for f, path in zip(selected, paths, strict=True):
                flux = {}
                word = arm.copy()
                for u, v in path:
                    t = swap_term(word[u], word[v])
                    word[u], word[v] = t.left, t.right
                    j = s.full.index[tuple(sorted((u, v)))]
                    flux[j] = flux.get(j, 0) + t.flux * (1 if u < v else -1)
                require(word == arm, "Unreturned stock")
                expected = {
                    j: -CHARGE_THIRDS[arm[a]] * z for j, z in s.full.curl[f].items()
                }
                require(
                    {j: x for j, x in flux.items() if x}
                    == {j: x for j, x in expected.items() if x},
                    "Tour",
                )
    return dict(owners=len(graph), max_swaps=max(map(len, paths)))


def fit(s, v, W, edge, q):
    x = v.kick(*edge) / sqrt(2 * KAPPA)
    coeff = v.c[s.full.index[edge]].toarray().ravel()
    L = (v.c.T @ v.c).tocsr()
    potential = np.r_[0, spsolve(L[1:, 1:], coeff[1:])]
    require(np.linalg.norm(potential @ W - x) < 1e-11, "Incomplete lift")
    estimates = []
    for radius in [-1, 0, 1, 2, 4, 8]:
        sites = sorted(
            (f for f in s.dual if s.dp[f] <= radius), key=lambda f: (s.dp[f], f)
        )
        sub = W[sites]
        if sites:
            residual = x - np.linalg.solve(sub @ sub.T, sub @ x) @ sub
        else:
            residual = x
        exact = np.exp(-q * q * (residual @ residual))
        modes = np.vstack([np.zeros_like(x), sub, -sub])
        m = q * q * (modes @ modes.T)
        d = np.diag(m) / 2
        G = np.exp(m - d[:, None] - d[None, :])
        r = np.exp(-0.5 * q * q * np.sum((modes + x) ** 2, axis=1))
        lower = r @ np.linalg.solve(G, r)
        require(lower <= exact + 1e-12, "Projection")
        estimates.append(
            dict(
                radius=radius,
                faces=len(sites),
                periodic=round(float(lower), 10),
                real=round(float(exact), 10),
            )
        )
        if radius == 2:
            local = (sites, G, r)
    return estimates, local


def score(gram, response, n):
    """A feasible variational witness. Any weights give a lower bound."""
    second = 1 + len(response) // 2
    ix = [0, *range(1, n + 1), *range(second, second + n)]
    g = gram[np.ix_(ix, ix)]
    y = response[ix]
    b = np.linalg.solve(g, y)
    l1 = np.abs(b).sum()
    estimate = 2 * (b @ y) - b @ g @ b
    lower = estimate - ERROR * (2 * l1 + l1 * l1)
    return dict(
        faces=n,
        squared_lower=float(np.floor(1e8 * lower) / 1e8),
        norm1=round(float(l1), 7),
    )


def acquire(G, r, rng):
    def observe(values):
        p = np.round((1 - values) / 2, 13)
        counts = rng.binomial(SHOTS, p)
        z = 1 - 2 * counts / SHOTS
        require(np.max(abs(z - values)) < ERROR, "Count interval")
        return counts.tolist(), z

    rows = np.triu_indices(len(r), 1)
    gram, values = observe(G[rows])
    g = np.eye(len(r))
    g[rows] = values
    g[rows[::-1]] = values
    counts, z = observe(np.array([r, -r]))
    copy, _ = observe(np.zeros(1))
    return dict(
        gram=gram,
        signs=counts,
        copied=copy[0],
        bounds=[score(g, (z[0] - z[1]) / 2, n) for n in [0, 1, 6, 16]],
    )


def run():
    s = Survey(4)
    reg = receipt(s)
    v = Vacuum(s.full)
    W = (v.c.T @ v.c) @ v.modes / sqrt(2 * KAPPA)
    rng = np.random.default_rng(SEED)
    records = {}
    for q, edge in EDGES.items():
        forecast, (sites, G, r) = fit(s, v, W, edge, q)
        require(
            len(sites) == 16 and max(s.dp[f] for f in sites[:6]) <= 1, "Aperture order"
        )
        routes = check_tours(s, sites, edge)
        records[str(q)] = dict(
            edge=list(edge), routes=routes, forecast=forecast, **acquire(G, r, rng)
        )
    return dict(
        run={k: v for k, v in reg.items() if k != "packet_overlap"},
        sites=sites,
        shots=SHOTS,
        seed=SEED,
        error=ERROR,
        rows=records,
        lift=certificate(s, v, W),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    out = run()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", out), "Changed measurements")
        print("Verified aperture counts and phase lift.")
    else:
        print(json.dumps(out, separators=(",", ":")))
