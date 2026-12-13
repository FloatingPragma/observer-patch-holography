"""Endpoint transpositions and whole field work in the two camera trees."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from hashlib import sha256

import networkx as nx
import sympy as sp

from .read import HERE, camera, frame, require


def move(edges, labels, path):
    # Exchange just the ends and restore all intermediate labels.
    changed = labels.copy()
    impulse = [0] * len(edges)
    outward = list(zip(path, path[1:]))
    for a, b in outward + outward[:-1][::-1]:
        i = edges.index(tuple(sorted((a, b))))
        term = camera.swap_term(changed[a], changed[b])
        changed[a], changed[b] = term.left, term.right
        impulse[i] += (1 if a < b else -1) * int(term.flux)
    expected = labels.copy()
    expected[path[0]], expected[path[-1]] = expected[path[-1]], expected[path[0]]
    require(changed == expected, "Return sites")
    return impulse


def trial(graph, w, name, registered):
    sites, p = w["sites"], w["probe"]
    edges, _, _, order = frame(graph, sites)
    h = nx.Graph(edges)
    paths = [z for u in order[9:] if u != p for z in nx.all_simple_paths(h, p, u)]
    tree = graph.subgraph(sites + [p])
    design = sp.Matrix([[int(x == a) - int(x == b) for a, b in edges] for x in order])
    require(design[:9, :].rank() == 9, "Cut rank")
    U = sp.Matrix(
        [move(edges, {x: (5 if x == p else 0) for x in order}, z) for z in paths]
    )
    require(design[:9, :] * U.T == sp.zeros(9, len(paths)), "Exterior contrast")
    basis = U.T.rref()[1]
    require(len(basis) == len(edges) - 9, "Complete return span")
    B = U[list(basis), :]
    gram = B * B.T
    inverse = gram.inv()
    result = dict(paths=paths, rank=len(basis), basis=basis, gram=gram.tolist())
    for sector, probe in enumerate("NP"):
        total = [F() for _ in paths]
        least = F()
        sharp = []
        for key in product(range(3), repeat=4):
            labels = {x: int(x in sites) for x in order}
            labels[p] = 4 + sector
            for i, r in enumerate(key[:3]):
                labels[sites[3 * i + r]] = 5 if (i == key[-1]) == sector else 4
            weight = F((1, 4, 1)[key[-1]], 162)
            q = {x: int(camera.Q[labels[x]]) for x in order}
            # Independent integration from each leaf to the root of the tree.
            flow = [0] * len(edges)
            pending = q.copy()
            for a, b in reversed(list(nx.bfs_edges(tree, p))):
                flow[edges.index(tuple(sorted((a, b))))] = (
                    1 if a > b else -1
                ) * pending[b]
                pending[a] += pending[b]
            require(
                design * sp.Matrix(flow) == sp.Matrix([q[x] for x in order]),
                "Integrated flux",
            )
            whole = sum(u * u for u in flow)
            costs = []
            for k, path in enumerate(paths):
                d = move(edges, labels, path)
                require(d == [int(sector * t) for t in U.row(k)], "Path current")
                cost = F(sum((x + y) ** 2 for x, y in zip(flow, d, strict=True)), 18)
                total[k] += weight * cost
                costs.append(cost)
            least += weight * min([F(whole, 18), *costs])
            pair = B * sp.Matrix(flow)
            if sector:
                measured = sp.Matrix(
                    [
                        (18 * costs[k] - whole - gram[j, j]) / 2
                        for j, k in enumerate(basis)
                    ]
                )
                require(measured == pair, "Calibrated polarization")
            charged = (whole - (pair.T * inverse * pair)[0]) / 18
            sharp.append(F(charged))
        require(
            sharp == list(map(F, registered[name + "-B" + probe]["sharp_prices"])),
            "Gram reconstruction",
        )
        result[probe] = {"paths": total, "adaptive_with_idle": least}
    return result


def run():
    registered = (HERE / "reading.json").read_bytes()
    released = (camera.HERE / "record.json").read_bytes()
    saved = json.loads(registered)
    require(
        sha256(released).hexdigest()
        == saved["pins"]["row_14/camera_release/record.json"],
        "Receipt",
    )
    g = camera.inventory(camera.camera.load_camera())
    results = {"reading_sha256": sha256(registered).hexdigest()}
    for name, w in zip(("I", "II"), json.loads(released)["layouts"], strict=True):
        results[name] = trial(g, w, name, saved["trials"])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    data = run()
    for name in ("I", "II"):
        print(name, data[name]["rank"], data[name]["N"], data[name]["P"])
    payload = json.dumps(data, default=str, indent=2) + "\n"
    path = HERE / "paths.json"
    if parser.parse_args().create:
        with path.open("x") as f:
            f.write(payload)
    require(path.read_text() == payload, "Path receipt")
