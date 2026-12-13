"""Sharp lower bounds over all integer currents on the incident graph."""

import argparse
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
import json

import networkx as nx
import sympy as sp

from .read import HERE, camera, require


def compute(g, w, p):
    sites = w["sites"]
    edges = sorted({tuple(sorted((a, b))) for a in sites for b in g[a]})
    graph = nx.Graph(edges)
    require(nx.is_connected(graph), "Footprint")
    outside = sorted(set(graph) - set(sites))
    tree = nx.minimum_spanning_tree(graph)
    cuts = []
    for a, b in edges:
        if not tree.has_edge(a, b):
            cuts.append(set())
        else:
            h = tree.copy()
            h.remove_edge(a, b)
            cuts.append(nx.node_connected_component(h, a))
    cycles = nx.cycle_basis(graph)
    require(len(cycles) <= 1, "Cycle rank")
    z = [0] * len(edges)
    if cycles:
        c = cycles[0]
        for a, b in zip(c, c[1:] + c[:1], strict=True):
            z[edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    zz = sum(x * x for x in z)
    D = sp.Matrix(
        [[int(a == i) - int(b == i) for a, b in edges] for i in sites + outside]
    )
    require(D * sp.Matrix(z) == sp.zeros(len(graph), 1), "Loop closure")
    rows = []
    mean = F()
    for a, b, c, j in product(range(3), repeat=4):
        q = dict.fromkeys(sites, 1)
        for i, t in enumerate((a, b, c)):
            q[sites[i * 3 + t]] = -3 if (i == j) == p else 0
        prices = []
        for t in outside:
            labels = q | {x: -3 * int(x == t) * p for x in outside}
            x = [sum(labels[u] for u in r) for r in cuts]
            require(
                D * sp.Matrix(x) == sp.Matrix([labels[u] for u in sites + outside]),
                "Flux",
            )
            index = -sum(v * w for v, w in zip(x, z, strict=True)) // zz if zz else 0
            prices.append(
                min(
                    sum((v + k * w) ** 2 for v, w in zip(x, z, strict=True))
                    for k in (index, index + 1)
                )
            )
        rows.append(min(prices))
        mean += F((1, 4, 1)[j] * min(prices), 162 * 18)
    return {"cycle_length": zz, "least_raw_squares": rows, "mean": mean}


def run():
    graph = camera.inventory(camera.camera.load_camera())
    raw = (camera.HERE / "record.json").read_bytes()
    inputs = json.loads(raw)
    result = {"input_sha256": sha256(raw).hexdigest()}
    for name, w in zip(("I", "II"), inputs["layouts"], strict=True):
        result[name] = {label: compute(graph, w, p) for p, label in enumerate("NP")}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    result = run()
    for name in ("I", "II"):
        print(name, [r["mean"] for r in result[name].values()])
    path = HERE / "integer.json"
    payload = json.dumps(result, default=str, indent=2) + "\n"
    if parser.parse_args().create:
        with path.open("x") as f:
            f.write(payload)
    require(path.read_text() == payload, "Receipt drift")
