"""Infer a tree, local order and charge currents from the two first-hit surveys.

The reader is given the tree class with one visit per edge. It sees neither
the list of contacts nor a schedule, an external clock or a station table.
"""

import json
from itertools import combinations
from math import atanh, pi, sin, sqrt

import networkx as nx
import numpy as np
from scipy.optimize import brentq

from . import compass_map as compass
from .journal_return import ENDS, M
from .registration import HERE, digest


def order(f):
    # Suppose there is exactly one use of each edge of a tree. No
    # nonadjacent pair has a time-ordered path in both directions.
    ok = abs(f) > 0.1
    g = nx.Graph()
    g.add_nodes_from(M)
    for i, j in combinations(range(9), 2):
        if ok[i, j] and ok[j, i]:
            g.add_edge(M[i], M[j], name=M[i] + M[j])
    if not nx.is_tree(g):
        raise ValueError("Reciprocal responses have not forced a spanning tree")
    deps = nx.DiGraph()
    deps.add_nodes_from(data["name"] for _, _, data in g.edges(data=True))
    for k in M:
        for a, b in combinations(g[k], 2):
            ab = ok[M.index(b), M.index(a)]
            ba = ok[M.index(a), M.index(b)]
            if ab == ba:
                raise ValueError("No unique witnessed order at " + k)
            x, y = (a, b) if ab else (b, a)
            deps.add_edge(g[k][x]["name"], g[k][y]["name"])
    if not nx.is_directed_acyclic_graph(deps):
        raise ValueError("Conflicting visits")
    return g, deps


def interval(p):
    # Common declared exchange action. The magnitudes of the price
    # offset and modular interval are inferred from the frequency.
    g = pi / 4
    w = brentq(lambda t: (g * sin(t) / t) ** 2 - p, g, pi, xtol=5e-15)
    assert g < w < 0.786
    return w / atanh(sqrt(1 - (g / w) ** 2))


def clock(first):
    p = np.zeros((9, 9))
    for t in ENDS:
        p[[M.index(k) for k in t]] = (np.array(first[t], dtype=float)[:9, :3] / 2**66).T

    def hit(receiver, start):
        return sum(p[M.index(j), M.index(start)] for j in receiver)

    x = hit("K", "P")
    a, b = hit("VH", "V"), 1 - hit("VH", "X")
    c, d = hit("Z", "W"), 1 - hit("Z", "Z")
    delta = 5.5e-10
    raw = [[x - delta, x, x + delta]]
    for s, t, e in ((a, b, 2 * delta), (c, d, delta)):
        raw.append([1 - (s + q * e) / (t - q * e) for q in (1, 0, -1)])
    return raw, np.array([[interval(p) for p in row] for row in raw])


def survey(team, raw, g):
    cells = {i: compass.stock(raw["counts"][i], raw["ports"][i]) for i in M}
    links = {}
    for a, b in g.edges():
        i, j = sorted((a, b), key=M.index)
        reply = compass.complete(raw["pulses"][i + j])
        links[i + j] = compass.join(reply)
        links[j + i] = compass.join(reply.T)
    axes, words = compass.extend(team, links)
    metric = np.array(cells[team]["gram"])
    for i, q in zip(M, axes, strict=True):
        assert abs(q @ metric @ q.T - cells[i]["gram"]).max() < 2 * compass.GRAM
    return {
        "positions": (words @ cells[team]["directions"]).tolist(),
        "words": words.tolist(),
        "links": links,
    }


def contributions(g, row):
    before, after = np.asarray(row[:2])
    f = {}
    for a, b in g.edges():
        h = g.copy()
        h.remove_edge(a, b)
        # Sum from leaves toward the crossing, with a fixed sibling
        # order. Hash order would change the last digit on replay.
        nodes = nx.dfs_postorder_nodes(h, b, sort_neighbors=sorted)
        part = [M.index(j) for j in nodes]
        f[a + b] = (after - before)[part].sum()
    return f


def history(before, values, stops):
    e = np.eye(9)

    def step(edge):
        a, b = map(M.index, edge)
        return values[edge] * (e[b] - e[a])

    return np.stack([before] + [before + sum(step(k) for k in mark) for mark in stops])


def make():
    files = [
        HERE / (n + ".json")
        for n in ("journal_return", "patch_arrivals", "compass_signals")
    ]
    journal, hits, field = [json.loads(p.read_bytes()) for p in files]
    assert len({x["manifest_sha256"] for x in (journal, hits, field)}) == 1
    assert digest(files[1]) == journal["calibration"]
    f = np.array(journal["free_real"]) + 1j * np.array(journal["free_imag"])
    tree, deps = order(f)
    layers = [sorted(s) for s in nx.topological_generations(deps)]
    # The three local clock formulas below are for this inferred case.
    assert layers == [["PK"], ["PV"], ["PW", "VX"], ["VH", "WZ", "XT"], ["WY"]]
    turns = [k for group in layers for k in group if "P" in k]
    causes = [sorted(nx.ancestors(deps, k) | {k}) for k in turns]
    earliest = [sorted(e for layer in layers[:k] for e in layer) for k in range(1, 6)]
    probs, times = clock({n: hits["teams"][n]["first"] for n in ENDS})
    surveys = {k: survey(k, field["teams"][k], tree) for k in "PT"}
    x, y = [np.array(surveys[k]["positions"]) for k in "PT"]
    u, _, v = np.linalg.svd((y[1:4] - y[0]).T @ (x[1:4] - x[0]))
    r = u @ v
    shift = x[0] - y[0] @ r
    assert np.linalg.norm(y @ r + shift - x, axis=1).max() < 3e-7
    ans = {}
    for n, row in journal["predictions"].items():
        flow = contributions(tree, row)
        before = np.array(row[0])
        matched = history(before, flow, earliest)
        past = history(before, flow, causes)
        assert np.max(abs(matched[-1] - row[1])) < 2e-7
        point = past @ x
        speed = np.diff(point, axis=0) / times[:, 1, None]
        other = past @ y @ r + shift
        velocity = np.diff(other, axis=0) / times[:, 1, None]
        ans[n] = {
            "current": flow,
            "matched": matched.tolist(),
            "past": past.tolist(),
            "position_P": point.tolist(),
            "velocity_P": speed.tolist(),
            "position_T": (past @ y).tolist(),
            "velocity_T": (np.diff(past @ y, axis=0) / times[:, 1, None]).tolist(),
            "position_gap": np.linalg.norm(point - other, axis=1).max(),
            "velocity_gap": np.linalg.norm(speed - velocity, axis=1).max(),
            "least_step": np.linalg.svd(np.diff(point, axis=0), compute_uv=False)[-1],
            "third_difference": np.linalg.norm((matched[3] - past[3]) @ x),
        }
    return {
        "manifest_sha256": journal["manifest_sha256"],
        "sources": {p.name: digest(p) for p in files},
        "pairs": sorted(deps.nodes()),
        "precedes": sorted([list(e) for e in deps.edges()]),
        "earliest": layers,
        "causal_past": causes,
        "transfer": probs,
        "intervals": times.tolist(),
        "stations": surveys,
        "matrix": r.tolist(),
        "translation": shift.tolist(),
        "predictions": ans,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
