"""Fixed, outcome-resolved readout after two forward comparisons in a Level 202 camera."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from ....electric import CHARGE_THIRDS as Q, swap_term
from ...row_13.contrast_floor.camera import measure as camera

HERE = Path(__file__).resolve().parent
PIN = HERE.parent.parent / "row_13/contrast_floor/camera/readings.json"
UNIT = 10**7


def inventory(owners):
    """Use only the mutual enrollments. A missing neighbour cannot be treated as a vacancy."""
    return nx.Graph(
        (a, b)
        for a, o in owners.items()
        for b, s in zip(o.peers, o.services, strict=True)
        if b is not None and s >> 4 != 3
    )


def tip_filter(g, owners, groups):
    """Find the least work in number of swaps among two returned transpositions."""
    tips = [a for group in groups for a in group[1:]]
    ray = camera.singlet(((0, 1), (2, 3), (4, 5)))
    assert len(ray) == 48 and set(ray.values()) == {-1, 1}
    seed = tuple(owners[t].colour for t in tips)
    assert 2 not in seed and seed not in ray
    # Every supported colour word has exactly two of each label.
    assert all(sorted(w) == [1, 1, 2, 2, 3, 3] for w in ray)
    donors = [v for v in g if owners[v].colour == 2]
    tours = {}
    for i, t in enumerate(tips):
        paths = nx.single_source_shortest_path(g, t)
        for d in donors:
            if d in paths:
                path = paths[d]
                tours[i, d] = list(zip(path, path[1:])) + list(
                    zip(path[-3::-1], path[-2:0:-1])
                )
    plans = []
    for i, j in combinations(range(6), 2):
        word = tuple(2 if u in (i, j) else v for u, v in enumerate(seed))
        if word not in ray:
            continue
        for a, first in [(d, t) for (k, d), t in tours.items() if k == i]:
            for b, second in [(d, t) for (k, d), t in tours.items() if k == j]:
                if a != b:
                    plans.append((len(first) + len(second), first, second, word))
    cost, first, second, word = min(plans)
    # Both returned transpositions restore every intermediate label and flux.
    for tour in [first, second]:
        start, end = tour[0][0], tour[len(tour) // 2][1]
        labels = {a: a for edge in tour for a in edge}
        origin = labels.copy()
        origin[start], origin[end] = end, start
        for a, b in tour:
            assert g.has_edge(a, b)
            labels[a], labels[b] = labels[b], labels[a]
        assert labels == origin
        # The transport graph of each single tour is a path. The exchanged
        # endpoints have equal charge, so every accumulated link change is zero.
        assert owners[start].settled == owners[end].settled == 1
    assert (
        tuple(2 if v in [first[0][0], second[0][0]] else owners[v].colour for v in tips)
        == word
    )
    return dict(
        seed=seed,
        after=word,
        swaps=cost,
        tours=[first, second],
        overlap_squared=["0", "1/48"],
        independent_mixed="1/729",
    )


def voltage_certificates(g, owners, sites):
    """Trial potentials certify the invisible gradient piece on *any* exterior."""
    # Zero at any cut of the camera. No continuation supplied outside.
    nodes = sorted(nx.node_connected_component(g, sites[0]))
    interior = [v for v in nodes if None not in owners[v].peers]
    # The terminal probe is a grounded boundary connected to the component.
    assert 0 < len(interior) < len(nodes) and set(sites) <= set(interior)
    order = interior + sorted(set(nodes) - set(interior))
    index = {v: i for i, v in enumerate(order)}
    edges = [(index[a], index[b]) for a, b in g.subgraph(nodes).edges]
    basis = np.eye(len(interior), dtype=int)[:, [index[a] for a in sites]]
    lap = nx.laplacian_matrix(g.subgraph(nodes), nodelist=order).tocsc()
    potentials = spsolve(lap[: len(interior), : len(interior)], basis)
    z = np.vstack(
        [
            np.rint(potentials * UNIT).astype(np.int64),
            np.zeros((len(nodes) - len(interior), 9), dtype=np.int64),
        ]
    )
    # Use Python integers for every certificate. Optimality is unnecessary.
    result = {}
    for i, j in combinations(range(9), 2):
        x = [int(zv[i]) - int(zv[j]) for zv in z]
        delta = x[index[sites[i]]] - x[index[sites[j]]]
        norm = sum((x[a] - x[b]) ** 2 for a, b in edges)
        assert norm > 0 and delta > 0
        result[i, j] = F(delta**2 * 10**6 // norm, 10**6)
    return result


def response(length, lower, delta, n):
    """Lower bound the overlap. h=1/3, kappa=18, squared frequency <=9."""
    assert 0 <= n <= 2 and 0 < lower <= length
    # 1/(72 sqrt(27/4)) < 5346/1e6. At n=2 the maximum is three times larger.
    r = F(5346, 10**6) * (0, 1, 3)[n] * delta**2 * (length - lower)
    # Round up first. Odd Taylor truncation has a positive remainder.
    r = F(-(-r * 10**8 // 1), 10**8)
    assert 0 <= r < 2
    term = value = F(1)
    for k in range(1, 16):
        term *= -r / k
        value += term
    return F(value * 10**10 // 1, 10**10)


def strict(owners, w):
    groups = w["groups_weak_first"]
    keys = [t[0] for t in groups] + [w["probe"]]
    assert w["strict_links"] == [
        tuple(sorted((keys[0], keys[3]))),
        tuple(sorted(keys[1:3])),
    ]
    by = {}
    for a, b in product(*camera.born(owners, w["strict_links"])):
        labels = {}
        for (x, y), term in zip(w["strict_links"], [a, b], strict=True):
            labels[x], labels[y] = term.left, term.right
            assert term.flux == Q[term.left] - owners[x].incoming
        k = labels[w["probe"]]
        (minority,) = [i for i in range(3) if labels[keys[i]] == k]
        vec = by.setdefault((k, a.collar, b.collar), [0] * 3)
        vec[minority] += F(a.amplitude * b.amplitude)
    assert len(by) == 8
    for v in by.values():
        assert v[0] == 0 and v[1] == -v[2] and abs(v[1]) == F(1, 4)
        # Project the two outer weak positions on their even return.
        out = [v[2] / 2, v[1], v[2] / 2]
        assert [a / out[1] for a in out] == [F(-1, 2), 1, F(-1, 2)]
        assert sum(t * t for t in out) == F(3, 32)
    return str(4 * F(3, 32) * F(1, 27) * F(1, 48))


def field(tree, sites, probe):
    # Rows of the map from sharp stock charges to the unique balanced tree flux.
    cuts = []
    for a, b in sorted(tree.edges):
        h = tree.copy()
        h.remove_edge(a, b)
        cuts.append(
            [int(v in nx.node_connected_component(h, a)) for v in sites + [probe]]
        )
    return np.array(cuts, dtype=int)


def trial(sites, probe, tree, cert, p, focus=1):
    # Each sign class has one exceptional label. For N it is upper, for P lower.
    weights = [1, 1, 1]
    weights[focus] = 2
    sources = {}
    for u in product(range(3), repeat=4):
        word = [1] * 9
        for k, j in enumerate(u[:3]):
            word[k * 3 + j] = 4 if (k == u[3]) != p else 5
        sources[tuple(word)] = weights[u[3]]
    assert len(sources) == 81 and sum(v * v for v in sources.values()) == 162
    cut = field(tree, sites, probe)
    center = nx.center(tree.subgraph(sites))
    assert (
        center == nx.barycenter(tree.subgraph(sites)) == [47957857]
        and center[0] in sites[3:6]
    )
    distances = nx.single_source_shortest_path_length(tree, center[0])
    paths = {
        (i, j): nx.shortest_path(tree, sites[i], sites[j])
        for i, j in combinations(range(9), 2)
    }
    means = [F() for _ in sites]
    work = F()
    score = Counter()
    matrix = Counter()
    for word, r in sources.items():
        q = np.array([Q[v] for v in word] + [-3 * p])
        assert sum(q) == 0
        currents = cut @ q
        weight = F(r * r, 162)
        work += weight * int(currents @ currents) / 18
        for i in range(9):
            means[i] += weight * int(q[i]) / 3
        if focus != 1:
            continue
        count = 0
        for (i, j), path in paths.items():
            other = list(word)
            stock = swap_term(word[i], word[j])
            other[i], other[j] = stock.left, stock.right
            other = tuple(other)
            if other not in sources or word == other:
                continue
            diff = cut @ (np.array([Q[v] for v in other] + [-3 * p]) - q)
            assert int(diff @ diff) == stock.flux**2 * (len(path) - 1)
            count += 1
            for n in range(3):
                value = response(len(path) - 1, cert[i, j], stock.flux, n)
                score[n, "raw"] += F(r * sources[other], 162) * value
                score[n, "weighted"] += value / 81
                if n == 2:
                    matrix[i, j] += value / 81
        assert count == 8
    shells = Counter()
    for v, x in zip(sites, means, strict=True):
        shells[distances[v]] += x
    out = dict(
        mean_e=[str(x) for x in means],
        triple_e=[str(sum(means[g : g + 3])) for g in (0, 3, 6)],
        radial_e=[str(shells[k]) for k in sorted(shells)],
        work=str(work),
        probe_work=str(F(p, 2)),
    )
    if focus == 1:
        assert sum(matrix.values()) == score[2, "weighted"] > 7
        assert score[1, "raw"] > 7
        out["lower"] = {
            name: [str(score[n, name]) for n in range(3)]
            for name in ("raw", "weighted")
        }
        out["resolved"] = [
            dict(
                pair=[sites[i], sites[j]],
                path=paths[i, j],
                gradient_lower=str(cert[i, j]),
                score_lower=str(matrix[i, j]),
            )
            for i, j in sorted(paths)
        ]
    return out


def run():
    owners = camera.load_camera()
    panel, _ = camera.scan(owners)
    saved = json.loads(PIN.read_bytes())
    assert json.loads(json.dumps(panel)) == {
        k: v for k, v in saved.items() if k != "native"
    }
    g = inventory(owners)
    receipt = {
        k: saved[k]
        for k in ("release", "run", "manifest_sha256", "uncompressed_camera_sha256")
    }
    receipt["camera_sha256"] = sha256(PIN.read_bytes()).hexdigest()
    receipt["footprints"] = [
        c["component_id"] for c in saved["native"]["catalogue_seams"]
    ]
    receipt["layouts"] = []
    for w in panel["witnesses"]:
        groups = w["groups_weak_first"]
        sites = list(sum(groups, ()))
        probe = w["probe"]
        tree = g.subgraph(sites + [probe]).copy()
        assert nx.is_tree(tree) and tree.degree(probe) == 1
        assert {
            tuple(sorted((i // 3, j // 3)))
            for i, j in combinations(range(9), 2)
            if tree.has_edge(sites[i], sites[j]) and i // 3 != j // 3
        } == {(0, 1), (1, 2)}
        tips = tip_filter(g, owners, groups)
        cert = voltage_certificates(g, owners, sites)
        case = dict(
            sites=sites,
            probe=probe,
            offsets=[owners[v].key for v in sites + [probe]],
            tips=tips,
            selected_probability_per_probe=strict(owners, w),
        )
        for p, name in enumerate(["N", "P"]):
            case[name] = trial(sites, probe, tree, cert, p)
            case[name]["outer_focus"] = trial(sites, probe, tree, cert, p, 2)
        receipt["layouts"].append(case)
    return receipt


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    path = HERE / "record.json"
    receipt = run()
    if "--write" in sys.argv:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == json.loads(json.dumps(receipt))
    for row in receipt["layouts"]:
        print(row["tips"], row["selected_probability_per_probe"])
        for name in "NP":
            x = row[name]
            print(
                name,
                x["triple_e"],
                x["radial_e"],
                x["work"],
                x["outer_focus"]["triple_e"],
                {k: [float(F(v)) for v in vs] for k, vs in x["lower"].items()},
            )
