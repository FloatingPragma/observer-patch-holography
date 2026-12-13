"""Work on the orthogonal component fixed by the nine charge readings."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ..camera_release import measure as camera

HERE = Path(__file__).resolve().parent
M1 = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
M202 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def frame(graph, sites):
    e = sorted({tuple(sorted((s, b))) for s in sites for b in graph[s]})
    order = sites + sorted(set(sum(e, ())) - set(sites))
    D = sp.Matrix([[int(x == a) - int(x == b) for a, b in e] for x in order])
    Di = D[:9, :]
    G = (Di * Di.T).inv()
    K = Di.T * G
    require(Di * K == sp.eye(9) and (K * Di).T == K * Di, "Projector")
    return e, np.array(D.tolist(), dtype=int), np.array(K.tolist(), dtype=object), order


def crossing(a, b, e, labels):
    """No transfer on an equal-charge edge. Bring in an unequal adjacent stock."""
    if camera.Q[labels[a]] != camera.Q[labels[b]]:
        return []
    g = nx.Graph(e)
    g.remove_edge(a, b)
    options = []
    for start in [a, b]:
        for v, path in nx.single_source_shortest_path(g, start).items():
            if camera.Q[labels[v]] != camera.Q[labels[start]]:
                # The path must not touch the other endpoint.
                if (a if start == b else b) not in path:
                    options.append((len(path), path[::-1]))
    require(options, "No unequal reference")
    path = min(options)[1]
    return list(zip(path, path[1:]))


def pulses(edges, initial, X):
    """Measure one contact at a time on the same sharp branch, then undo."""
    recovered = []
    lengths = Counter()
    for i, (a, b) in enumerate(edges):
        labels = initial.copy()
        field = list(map(int, X))
        before = crossing(a, b, edges, labels)
        order = before + [(a, b)]
        lengths[2 * len(order)] += 1
        total = 0
        for j, (u, v) in enumerate(order + order[::-1]):
            index = edges.index(tuple(sorted((u, v))))
            current = field[index]
            term = camera.swap_term(labels[u], labels[v])
            change = (1 if u < v else -1) * int(term.flux)
            energy = sum(z * z for z in field)
            labels[u], labels[v] = term.left, term.right
            field[index] += change
            delta = sum(z * z for z in field) - energy
            total += delta
            require(delta == 2 * change * current + change**2, "Meter")
            if j == len(before):
                require(change and index == i, "Signal")
                recovered.append(F(delta - change**2, 2 * change))
        require(labels == initial and field == list(X) and not total, "Return")
    require(list(X) == recovered, "Reconstruction")
    return recovered, lengths


def trial(graph, sites, probe, sector, weights, tree_test=False):
    edges, D, K, order = frame(graph, sites)
    interior = D[:9, :]
    counts = Counter()
    total = closed = held = F()
    possible = 0
    rows = []
    for key in product(range(3), repeat=4):
        probability = F(weights[key[3]], 27 * sum(weights))
        labels = {v: 0 for v in order}
        labels.update({x: 1 for x in sites})
        labels[probe] = 4 + sector
        for group, j in enumerate(key[:3]):
            labels[sites[3 * group + j]] = 5 if (group == key[3]) == sector else 4
        q = np.array([int(camera.Q[labels[x]]) for x in order], dtype=int)
        require(sum(q) == 0 and sum(q[:9]) == 3 * sector, "Balanced")
        g = K @ q[:9]
        amount = F(g @ g) / 18
        total += probability * amount
        required = q - D @ g
        possible += int(all(x in (-3, 0, 1) for x in required))
        rows.append((key, amount))
        if not tree_test:
            continue
        tree = graph.subgraph(sites + [probe])
        require(nx.is_tree(tree), "Tree")
        X = []
        for a, b in edges:
            if not tree.has_edge(a, b):
                X.append(0)
                continue
            h = tree.copy()
            h.remove_edge(a, b)
            X.append(sum(q[order.index(i)] for i in nx.node_connected_component(h, a)))
        require(np.array_equal(D @ X, q), "Sharp probes")
        X = np.array(X, dtype=int)
        observed, counts0 = pulses(edges, labels, X)
        counts.update(counts0)
        require(np.array_equal(interior @ observed, q[:9]), "Signed cuts")
        require((X - g) @ g == 0, "Orthogonality")
        closed += probability * F(int(X @ X), 18)
        # Exchange the exterior probe with a vacant neighbour via the first
        # occupied owner and leave that owner in place.
        origin = sites[0]
        out = min(v for v in graph[origin] if v in order[9:] and v != probe)
        test = labels.copy()
        changed = X.copy()
        for u, v in [(probe, origin), (origin, out), (probe, origin)]:
            term = camera.swap_term(test[u], test[v])
            test[u], test[v] = term.left, term.right
            i = edges.index(tuple(sorted((u, v))))
            changed[i] += int(term.flux) * (1 if u < v else -1)
        require(
            all(test[v] == labels[v] for v in sites) and test[out] == labels[probe],
            "Return",
        )
        require(np.array_equal(interior @ changed, q[:9]), "Intervention")
        held += probability * F(int(changed @ changed), 18)
    data = {
        "price": total,
        "compatible_exterior_words": possible,
        "sharp_prices": [v for _, v in rows],
    }
    if tree_test:
        data.update(
            whole=closed,
            alternative=held,
            pulse_lengths={str(k): v for k, v in sorted(counts.items())},
        )
    return data


def run():
    pins = {}

    def get(p):
        raw = p.read_bytes()
        pins[str(p.relative_to(HERE.parents[1]))] = sha256(raw).hexdigest()
        return json.loads(raw)

    observation = get(HERE.parent / "camera_release/record.json")
    raw = get(HERE.parent / "partner_profile/readings.json")
    dual = get(HERE.parents[1] / "row_13/uniform_release/readings.json")
    require(
        observation["manifest_sha256"] == raw["level202_manifest_sha256"] == M202
        and dual["level1_manifest_sha256"] == raw["level1_manifest_sha256"] == M1,
        "Run",
    )
    chart = camera.camera.load_camera()
    g = camera.inventory(chart)
    rows = {}
    for name, w in zip(("I", "II"), observation["layouts"], strict=True):
        require(all(None not in chart[x].peers for x in w["sites"]), "Coverage")
        for j, weights in enumerate(((1, 4, 1), (1, 1, 4))):
            for p, label in enumerate(("N", "P")):
                t = trial(g, w["sites"], w["probe"], p, weights, not j)
                if not j:
                    require(t["whole"] == F(w[label]["work"]), "Energy")
                rows[name + ("-C" if j else "-B") + label] = t
    g = nx.Graph(raw["surveys"]["level1"])
    for row in dual["outcomes"]:
        sites = row["layout"]
        p = row["charge"]
        key = ("NP"[p]) + str(sites[-1])
        t = trial(g, sites[:9], sites[-1], p, (1, 1, 1))
        t["whole"] = F(row["released_work"])
        rows[key] = t
    return {"manifest_sha256": [M202, M1], "pins": pins, "trials": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    cli = parser.parse_args()
    result = run()
    for k, t in result["trials"].items():
        print(
            k,
            t["price"],
            float(t["price"]),
            t["compatible_exterior_words"],
            t.get("whole"),
            t.get("alternative"),
            t.get("pulse_lengths"),
        )
    data = json.dumps(result, default=str, indent=2) + "\n"
    path = HERE / "reading.json"
    if cli.create:
        with path.open("x") as f:
            f.write(data)
    require(path.read_text() == data, "Receipt drift")
