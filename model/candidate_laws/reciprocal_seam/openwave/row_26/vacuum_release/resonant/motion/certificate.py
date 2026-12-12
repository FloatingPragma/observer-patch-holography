"""Is every resonant source-shell placement blocked from moving the probe?"""

import numpy as np
import networkx as nx

from .release import Survey, grounded, station, sources
from ...composite.sample import spoke


def shell(s):
    return [
        dict((int(i), int(x[i])) for i in np.flatnonzero(x))
        for bank in sources(s)
        for x in bank.T
    ]


def bodies(s, center):
    S = {center: -3, **{int(a): 1 for a in s.g[center]}}
    result = [S]
    for a, b in spoke(s.g, center):
        w = S.copy()
        w[b] = w.pop(a)
        result.append(w)
    return result


def occupations(s):
    data, _, _, _, _ = station(s)
    emitters = shell(s)
    assert len(emitters) == 10
    for f, rows in data["samples"].items():
        if f == "0":
            continue
        for row in rows:
            x = row["owner"]
            for p in bodies(s, x):
                for q in emitters:
                    assert len(q | p) == 8
                    yield f, x, p, q, emitters


def trials(s):
    for f, x, p, q, emitters in occupations(s):
        z = q | p
        edges = sorted({tuple(sorted((int(i), int(j)))) for i in z for j in s.g[i]})
        for i, j in edges:
            delta = z.get(j, 0) - z.get(i, 0)
            if not delta:
                continue
            after = z.copy()
            a, b = after.pop(i, 0), after.pop(j, 0)
            if b:
                after[i] = b
            if a:
                after[j] = a
            if any(after == u | p for u in emitters):
                continue
            yield f, x, z, i, j, delta, "source" if i in q or j in q else "probe"


def paired(s):
    # All 11 other pentagons. Reflection produces ten neutral source
    # words around each, including either isolated resonant exchange.
    for f in sorted(i for i in s.dual if i and s.dual.degree(i) == 5):
        sites = sorted(j for j, x in s.faces.items() if f in x)
        assert len(sites) == 5
        for vacancy in sites:
            for lower in sites:
                if lower == vacancy or lower in s.g[vacancy]:
                    continue
                p = {i: (-3 if i == lower else 1) for i in sites if i != vacancy}
                for q in shell(s):
                    z = p | q
                    assert len(z) == 8
                    edges = sorted(
                        {tuple(sorted((int(i), int(j)))) for i in z for j in s.g[i]}
                    )
                    for i, j in edges:
                        d = z.get(j, 0) - z.get(i, 0)
                        if d:
                            yield (
                                f,
                                vacancy,
                                z,
                                i,
                                j,
                                d,
                                "source" if i in q or j in q else "probe",
                            )


def gap(pairs=False):
    s = Survey(4)
    L, solver = grounded(s)
    tests = list(paired(s) if pairs else trials(s))
    diameter = 2 * nx.eccentricity(nx.Graph(s.full.seams), 0)
    edges = sorted({(i, j) for _, _, _, i, j, _, _ in tests})
    nodes = np.array(
        sorted({a for e in edges for a in e} | {a for _, _, z, *_ in tests for a in z})
    )
    # Each column approximates the potential of a unit edge dipole.
    # Only potential drops matter. Ground 0 and measure its residual too.
    positions = {j: i for i, j in enumerate(nodes)}
    scale = 2**49
    bank = {}
    for k in range(0, len(edges), 24):
        subset = edges[k : k + 24]
        ids = np.arange(len(subset))
        i, j = np.array(subset).T
        B = np.zeros((len(s.g), len(ids)), np.int64)
        B[i, ids] = 1
        B[j, ids] = -1
        y = solver.solve(B[1:].astype(float))
        assert np.max(abs(y)) < 2
        z = np.zeros_like(B)
        z[1:] = np.rint(scale * y).astype(np.int64)
        residual = scale * B - L @ z
        assert np.max(abs(residual)) < 32
        err = abs(residual).sum(axis=0)
        for col, e in enumerate(subset):
            bank[e] = z[nodes, col], int(err[col])
    rows = {}
    internal = {}
    if pairs:
        rims = {
            f: {j for j, x in s.faces.items() if f in x}
            for f in [0, *set(w[0] for w in tests)]
        }
    for f, x, z, i, j, d, who in tests:
        y, err = bank[i, j]
        change = d * d * int(y[positions[i]] - y[positions[j]]) + 2 * d * sum(
            int(y[positions[k]]) * m for k, m in z.items()
        )
        # Each of the six positive units can be paired with one negative.
        # A non-adjacent unit dipole has oscillation at most diameter.
        bound = (d * d + 2 * abs(d) * 6 * diameter) * err
        lo = abs(change) - bound
        assert lo > 0, (f, x, z, i, j, d, change, bound)
        bucket = rows.setdefault((f, who), [0, float("inf"), 0])
        bucket[0] += 1
        bucket[1] = min(bucket[1], lo / scale)
        bucket[2] += int(change < 0)
        if pairs:
            rim = rims[0 if who == "source" else f]
            if i not in rim or j not in rim:
                continue
            after = {a: z.get(a, 0) for a in rim}
            after[i], after[j] = after[j], after[i]
            (hole,) = [a for a, t in after.items() if not t]
            (lower,) = [a for a, t in after.items() if t == -3]
            if lower in s.g[hole]:
                continue
            internal.setdefault(s.dp[f], []).append((lo, abs(change) + bound))
    ranges = {}
    for d, b in internal.items():
        x, y = zip(*b)
        n = len(x)

        def order(v):
            t = sorted(v)
            return np.array([t[0], (t[n // 2 - 1] + t[n // 2]) / 2, t[-1]]) / scale

        ranges[d] = (n, order(x), order(y))
    return rows, ranges


def separations():
    """All endpoint pairs of charge shells, with no hop-count restriction."""
    s = Survey(4)
    L, solver = grounded(s)
    S = 2**46
    graph = nx.Graph(s.full.seams)
    q = shell(s)
    dist = {i: nx.single_source_shortest_path_length(graph, i) for i in set().union(*q)}
    out = {}
    for f in sorted(i for i in s.dual if i and s.dual.degree(i) == 5):
        rim = sorted(j for j, x in s.faces.items() if f in x)
        words = []
        hist = []
        for a in rim:
            for b in rim:
                if a == b or b in s.g[a]:
                    continue
                p = {j: (-3 if j == b else 1) for j in rim if j != a}
                for x in q:
                    words.append(p | x)
                    hist.append(tuple(sorted(dist[i][j] for i in x for j in p)))
        assert len(words) == 100
        B = np.zeros((len(s.g), 100), np.int64)
        for j, z in enumerate(words):
            for i, m in z.items():
                B[i, j] = m
        p = solver.solve(B[1:].astype(float))
        assert np.max(abs(p)) < 16
        y = np.zeros_like(B)
        y[1:] = np.rint(p * S).astype(np.int64)
        residual = S * B - L @ y
        assert np.max(abs(residual)) < 128
        # Six unit dipoles of at most two bonds each.
        error = 12 * abs(residual).sum(axis=0)
        E = np.sum(y * B, axis=0)
        lower = abs(E[:, None] - E) - error[:, None] - error
        ids = np.array([hist.index(h) for h in hist])
        change = ids[:, None] != ids
        assert np.any(change)
        out[f] = (len(set(hist)), int(np.min(lower[change])) / S)
    return out


if __name__ == "__main__":
    print(gap())
    print(gap(True))
    print(separations())
