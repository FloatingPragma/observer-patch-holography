"""Ranges along and across two twelve-home v5 lines. No entropy or return weight enters."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import asin, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...... import dynamics
from ..returns import prefix

s = prefix.s
HERE = Path(__file__).resolve().parent
P, Q = s.SITES, prefix.RULER
OFFSET = s.SHORT - s.lens.BASE
LIMIT = 1 / 6


def graph():
    raw = (s.HERE / "sites.json").read_bytes()
    assert sha256(raw).hexdigest() == s.PIN
    first = s.read()
    second = prefix.ruler()
    assert first["line"] == [i + s.SHORT for i in P]
    assert second["homes"] == [i + s.SHORT for i in Q]
    rows = {r[0]: r for r in json.loads(raw)["rows"]}
    data = s.lens.ldc(rows)
    version = {r[0] - s.SHORT: np.array(r[2]) for r in data["rows"]}
    assert len(version) == 111
    g = nx.Graph()
    outside = set()
    for i in sorted(rows):
        for j, t in s.lens.links(rows[i]).items():
            if not t:
                continue
            if j in rows:
                assert s.lens.links(rows[j])[i] == t
                g.add_edge(i - OFFSET, j - OFFSET, order=t)
            else:
                outside.add(i - OFFSET)
    assert set(g) == set(version)
    assert all(np.all(abs(version[i] - version[j]) == 1) for i, j in g.edges)
    pair = {
        i: tuple(map(int, v[[0, 4]] - version[P[6]][[0, 4]]))
        for i, v in version.items()
    }
    assert len({tuple(t) for t in version.values()}) == len(set(pair.values()))
    assert all(-7 <= v <= 10 for xy in pair.values() for v in xy)
    assert all(
        pair[x] == (i - 6, i - 6) and pair[Q[i]] == (i - 6, i - 2)
        for i, x in enumerate(P)
    )
    # Collapse all possible unrepresented vertices into one zero-cost interior.
    lower = g.copy()
    lower.add_edges_from((i, -1) for i in outside)
    ld = dict(nx.all_pairs_shortest_path_length(lower))
    paths = {}
    for x in P:
        for y in Q:
            d = max(int(max(abs(version[x] - version[y]))), ld[x][y])
            route = min(nx.all_shortest_paths(g, x, y))
            assert len(route) - 1 == d
            paths[x, y] = route
    return g, pair, paths


def schedule(g, path):
    n = len(path)
    order = [g[i][j]["order"] for i, j in pairwise(path)]
    assert all(i != j for i, j in pairwise(order))
    edges = sorted(range(n - 1), key=lambda j: (order[j], path[j]))
    last = [0] * n
    layers = []
    for i in edges:
        k = max(last[i], last[i + 1])
        if k == len(layers):
            layers.append([])
        layers[k].append(i)
        last[i] = last[i + 1] = k + 1
    return layers


def echo(layers, n):
    """Exact first joint hit. Count the source's incident contacts and include every rejected path."""
    p = [0] * n
    p[0] = 1
    seen = [0] * n
    marks = 0
    for step in range(1, 2 * n * len(layers) + 1):
        active = layers[(step - 1) % len(layers)]
        for word in (p, seen):
            nxt = [2 * z for z in word]
            for i in active:
                nxt[i] = nxt[i + 1] = word[i] + word[i + 1]
            word[:] = nxt
        if n - 2 in active:
            seen[-1] += p[-1]
            p[-1] = 0
        assert sum(p) + sum(seen) == 2**step
        if 0 in active:
            marks += 1
            if seen[0]:
                return marks - 1, F(seen[0], 2**step)
    raise AssertionError("No echo")


def native(g, path):
    """Independent sector probability check on the local parallax probes."""
    n = len(path)
    edges = sorted(
        pairwise(range(n)),
        key=lambda e: (g[path[e[0]]][path[e[1]]]["order"], path[e[0]]),
    )
    sct = dynamics.Sector(edges, {i: 4 * int(i == 0) for i in range(n)}, [0] * (n - 1))
    assert not np.any(sct.fluxes)
    layers = [[edges[k][0] for k in row] for row in sct.layers]
    assert layers == schedule(g, path)
    loc = [w.index(4) for w in sct.words]
    moves = [abs(expm(-1j * sct._generator(row))) ** 2 for row in sct.layers]
    q = np.zeros((n, 2))
    q[loc.index(0), 0] = 1
    trace = []
    for step in range(2 * n * len(layers)):
        k = step % len(layers)
        q = moves[k] @ q
        if n - 2 in layers[k]:
            j = loc.index(n - 1)
            q[j] = [0, sum(q[j])]
        if 0 in layers[k]:
            trace.append(q[loc.index(0), 1])
            if len(trace) == n:
                break
    assert max(abs(v) for v in trace[:-1]) < 1e-15
    assert abs(trace[-1] - 4.0 ** (1 - n)) < 1e-14


def timing(g, path):
    d = len(path) - 1
    for line in (path, path[::-1]):
        result = echo(schedule(g, line), len(line))
        assert result == (d, F(1, 4**d))
    return d


def distance(k, w, da, db):
    if k == 0:
        return sqrt((1 - w) * da**2 + w * db**2)
    return 2 * asin(sqrt((1 - w) * sin(k * da / 2) ** 2 + w * sin(k * db / 2) ** 2)) / k


def sum_rule(k, r, t):
    if k == 0:
        return (r * r + t * t) / 16
    return (sin(k * r / 2) ** 2 + sin(k * t / 2) ** 2) / sin(2 * k) ** 2


def fit(r, t, maximum=LIMIT):
    if not (0 < r < 4 and 0 < t < 4 and 0 < maximum < pi / 4):
        return None
    if sum_rule(0, r, t) > 1 + 1e-13 or sum_rule(maximum, r, t) < 1 - 1e-13:
        return None
    if abs(sum_rule(0, r, t) - 1) < 1e-13:
        return 0.0, (r / 4) ** 2
    lo, hi = 0, maximum
    for _ in range(64):
        m = (lo + hi) / 2
        if sum_rule(m, r, t) < 1:
            lo = m
        else:
            hi = m
    return hi, (sin(hi * r / 2) / sin(2 * hi)) ** 2


def control(g, pair, k, w):
    for i, j in g.edges:
        a, b = pair[i]
        c, d = pair[j]
        assert abs(distance(k, w, c - a, d - b) - 1) < 1e-13
    for line in (P, Q):
        for i in range(12):
            for j in range(i):
                assert abs(distance(k, w, i - j, i - j) - (i - j)) < 1e-13
    profile = [distance(k, w, 4 - i, 8 - i) for i in range(3, 10)]
    a, b = profile[1], profile[5]
    k0, w0 = fit(a, b)
    assert abs(k - k0) < 1e-11 and abs(w - w0) < 1e-11
    for i, d in enumerate(profile, 3):
        assert abs(distance(k0, w0, 4 - i, 8 - i) - d) < 1e-11
    return {
        "curvature_root": k,
        "fraction": w,
        "Q4_to_P3_through_P9": [round(x, 10) for x in profile],
    }


def receipt():
    g, pair, paths = graph()
    table = [[timing(g, paths[i, j]) for j in Q] for i in P]
    diag = [row[i] for i, row in enumerate(table)]
    calibration = []
    for line in (P, Q):
        for d in (1, 2):
            for i in range(12 - d):
                path = list(line[i : i + d + 1])
                assert timing(g, path) == d
                for sub in (path, path[::-1]):
                    native(g, sub)
                calibration.append(path)
    held = []
    for i in range(2, 11):
        path = min(z for z in nx.all_shortest_paths(g, Q[4], P[i]) if z[1] == 776)
        assert timing(g, path) == table[i][4]
        for sub in (path, path[::-1]):
            native(g, sub)
        d = len(path) - 1
        held.append(
            {
                "receiver": P[i],
                "path": path,
                "layers_left_index": schedule(g, path),
                "visits": d,
                "joint_probability": str(F(1, 4**d)),
            }
        )
    assert [i["visits"] for i in held] == [6, 5, 4, 3, 4, 3, 4, 5, 6]
    assert all(
        held[i - 2]["path"][-2] == P[i + 1 if i < 6 else i - 1]
        for i in (2, 4, 6, 8, 10)
    )
    other = [Q[4], 776, 779, P[7], P[6]]
    assert timing(g, other) == 4
    for sub in (other, other[::-1]):
        native(g, sub)
    assert fit(4, 4) is None
    return {
        "manifest": s.stream.PIN,
        "local_archive": s.PIN,
        "address_base": s.SHORT,
        "vertices": len(g),
        "edges": g.number_of_edges(),
        "projections": len(set(pair.values())),
        "source": list(P),
        "comparison": list(Q),
        "cross_counts": table,
        "paired_counts": diag,
        "reversible_calibration_pairs": len(calibration),
        "from_756": held,
        "other_midpoint_route": other,
        "alternative_ranges": [
            control(g, pair, k, w) for k, w in ((0, 0.5), (1 / 6, 0.5), (1 / 8, 1 / 3))
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--save", action="store_true")
    out = receipt()
    path = HERE / "receipts.json"
    if p.parse_args().save:
        path.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(out["paired_counts"], out["alternative_ranges"])
