"""Joint area lower bound from two adjacent windings and eight short transfers."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from math import isqrt
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.action_area import (
    faces,
    measure as act,
)

gate = act.gate
HERE = Path(__file__).resolve().parent


def ring(col):
    start = min(u for e in col for u in e)
    walk = [start]
    for _ in col:
        (following,) = [
            e[::sgn][1] for e, sgn in col.items() if e[::sgn][0] == walk[-1]
        ]
        walk.append(following)
    assert walk[-1] == start and len(set(walk)) == len(col) == 6
    return walk


def layout(graph, cols):
    first, second = [ring(cols[j]) for j in (15, 16)]
    area = set(first + second)
    border = nx.Graph(set(cols[15]) ^ set(cols[16]))
    assert len(area) == 10 and all(
        graph.degree(u) == 3 and border.degree(u) == 2 for u in area
    )
    (hub,) = set(cols[15]) & set(cols[16])
    spokes = {i: next(iter(set(graph[i]) - area)) for i in sorted(area - set(hub))}
    assert len(set(spokes.values())) == 8
    arcs = []
    for a in spokes:
        for b in spokes:
            if b <= a:
                continue
            p = nx.shortest_path(border, a, b)
            if set(p[1:-1]) <= set(hub):
                arcs.append([spokes[a], *p, spokes[b]])
    assert sorted(len(p) - 1 for p in arcs) == [3] * 6 + [4] * 2
    return [first, second, *arcs], sorted(area), list(hub)


def winding(graph, path):
    held = gate.support(graph, path[0], path[1:-1])
    assert len(held) == 3
    tree = nx.Graph(pairwise(path[:-1]))
    tree.add_edges_from(
        nx.bfs_edges(graph.subgraph([path[0], *held]), path[0], sort_neighbors=sorted)
    )
    labels = dict.fromkeys(tree, 0)
    labels[path[0]] = 1
    labels.update(zip(held, [2, 3, 5], strict=True))
    initial = gate.fields(tree, labels)
    initial[tuple(sorted(path[-2:]))] = 0
    assert all(initial[tuple(sorted(e))] == 0 for e in pairwise(path))
    out, d = gate.apply(labels, initial, list(pairwise(path)))
    assert out == labels
    return held, d, gate.compare(initial, d)


def trial(graph, path):
    def perform(p):
        if p[0] == p[-1]:
            return winding(graph, p)
        return gate.reference(graph, p, 1)

    held, d, read = perform(path)
    other, neg, back = perform(path[::-1])
    assert neg == {e: -x for e, x in d.items()}
    assert d == {tuple(sorted((a, b))): 1 if a > b else -1 for a, b in pairwise(path)}
    assert min(read.visibility_ppm_lower, back.visibility_ppm_lower) > 960000
    return dict(
        path=path,
        balances=[held, other],
        phases=[str(read.phase), str(back.phase)],
        visibility_ppm_lower=min(read.visibility_ppm_lower, back.visibility_ppm_lower),
        flux=[[a, b, x] for (a, b), x in sorted(d.items())],
    )


def bound(graph, stations, data, weights, magnetic):
    """Use only directed comparisons and measured action coefficients."""
    cov = []
    for u in stations:
        flows = []
        for test in data:
            x = {(a, b): v for a, b, v in test["flux"]}
            f = [x.get((u, v), 0) - x.get((v, u), 0) for v in sorted(graph[u])]
            assert len(f) == 3 and sum(f) == 0
            flows.append(f)

        def q(i, j):
            return sum(w * f[i] * f[j] for w, f in zip(weights, flows, strict=True))

        ds = [q(i, i) * q(j, j) - q(i, j) ** 2 for i, j in [(0, 1), (1, 2), (2, 0)]]
        assert ds[0] == ds[1] == ds[2] >= 0
        cov.append(dict(owner=u, entries=[q(0, 0), q(0, 1), q(1, 1)], det=ds[0]))
    electric = -sum(
        w * sum(map(F, trial["phases"])) for w, trial in zip(weights, data, strict=True)
    )
    assert min(electric, magnetic) > 0
    lower = sum(F(isqrt(v["det"] * 10**18), 10**9) for v in cov) / (electric * magnetic)
    return cov, electric, lower


def record(root=None):
    graph, rows, cols, counts, manifests = act.geometry(root)
    prev = json.loads((act.HERE / "record.json").read_bytes())
    assert prev == act.run()
    paired = faces.compare()
    assert paired == json.loads((act.HERE / "faces.json").read_bytes())
    paths, stations, hub = layout(graph, cols)
    act.certify(rows, cols, counts, [0, 1, 2, 5, 6, 15, 16])
    data = [trial(graph, p) for p in paths]
    assert data[0]["path"] == prev["closed_ring"]["path"]
    assert data[0]["phases"] == [prev["closed_ring"]["phase"]] * 2
    assert set(stations) <= nx.node_connected_component(graph, act.HOME)
    weights = [2, 2] + [1] * 8
    magnetic = F(paired["opposite_flux"])
    cov, cost, floor = bound(graph, stations, data, weights, magnetic)
    assert Counter(x["det"] for x in cov) == {8: 2, 5: 8}
    assert {x["owner"] for x in cov if x["det"] == 8} == set(hub)
    assert cost == F(50, 54) and magnetic == 12
    upper = F(paired["harmonic_millionths"]["64"][1], 10**6)
    assert floor > F("2.1190858") > upper
    assert bound(graph, stations, data, weights, 2 * magnetic)[2] < upper
    assert floor * F(99, 100) / F(101, 100) ** 2 > upper
    assert F("1.6309682414") < floor * F("0.8774") ** 2
    refined = [{6: 5, 3: 2, 4: 3}[len(x["path"]) - 1] for x in data]
    alt, charge, sharper = bound(graph, stations, data, refined, magnetic)
    assert Counter(x["det"] for x in alt) == {55: 2, 31: 4, 24: 4}
    assert charge == F(120, 54) and sharper > F("2.1262264") > floor
    return dict(
        reweight=dict(
            weights=refined,
            station_matrices=alt,
            electric_cost=str(charge),
            area_floor=str(sharper),
        ),
        release=prev["release"],
        manifests=manifests,
        survey_sha256=sha256((act.survey.HERE / "ports.json").read_bytes()).hexdigest(),
        reference_observer=act.HOME,
        paths=data,
        weights=weights,
        station_matrices=cov,
        electric_cost=str(cost),
        magnetic_cost=str(magnetic),
        area_floor=str(floor),
        upper_millionths=paired["harmonic_millionths"]["64"][1],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
