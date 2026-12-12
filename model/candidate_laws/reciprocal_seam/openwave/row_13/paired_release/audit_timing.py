"""Check every proposed endpoint and exhaust the positive cases by site subsets."""

import argparse
import json
from itertools import combinations, pairwise
from pathlib import Path

import networkx as nx
import numpy as np

from .audit_controls import CORE, HERE, Q, build, wiring


def subset_check(g, available, background, energy):
    """All nine occupied sites first. Then select the two uncharged sites and lower."""
    values = []
    for layout in combinations(sorted(available), 9):
        components = list(nx.connected_components(g.subgraph(layout)))
        if len(components) != 2:
            continue
        for uppers in combinations(layout, 2):
            for lower in layout:
                if lower in uppers:
                    continue
                neutral = set(uppers) | {lower}
                if any(len(part - neutral) != 3 for part in components):
                    continue
                q = background.copy()
                for u in layout:
                    q[u] = 0 if u in uppers else -3 if u == lower else 1
                values.append(energy(q))
    return min(values), len(values)


def verify(archive):
    receipt = json.loads((HERE / "timing.json").read_bytes())
    forms = json.loads((HERE / "connected.json").read_bytes())
    homes = json.loads(
        (HERE.parent / "recovered_constituents/readings.json").read_bytes()
    )["packings"]
    d = int(receipt["work_change_denominator"]) // 18
    g, K = wiring(archive, d)
    K = np.vectorize(int, otypes=[object])(K)
    results = {}
    moved = json.loads((HERE / "mobile.json").read_bytes())["answers"]
    for label, row in receipt["records"].items():
        order, ix, arm = label.split("/")
        centers, tips, ext = forms["orders"][order]["rows"][int(ix)][:3]
        x, field, colours = build(
            g, K, d, homes[order]["centres"], centers, tips, ext, arm
        )
        total = sum(v * v for v in field.values())
        assert total % d == 0
        background = [0 if z in CORE else Q[z] for z in x]
        available = nx.node_connected_component(
            g.subgraph([u for u, z in enumerate(x) if z in CORE | {0}]), colours[0]
        )

        def energy(q, total=total):
            assert sum(q) == 0
            return int(q[:-1] @ (K @ q[:-1])) - total // d

        a, b, L, R = row["placement"]
        sites = set(a + b)
        assert len(sites) == 9 and sites <= available
        assert {
            frozenset(part) for part in nx.connected_components(g.subgraph(sites))
        } == {frozenset(a), frozenset(b)}
        q = background.copy()
        for locations, items in ((a, L), (b, R)):
            assert sorted(v for _, v in items) in ([1] * 3, [-3, 1, 1, 1])
            assert len({u for u, _ in items}) == len(items)
            for u, value in items:
                assert u in locations
                q[u] = value
        assert energy(q) == int(row["change"])
        if row["exhausted_above"]:
            assert arm.count("D") == 1
            lowest, n = subset_check(g, available, background, energy)
            assert lowest == int(row["change"]) > 0 and n == row["tested"]
            results[label] = (len(available), n, lowest)
            control = moved[label]["guard" if order == "increasing" else "partner"]
            path = control["outside_path"]
            u, v = path[0], path[-1]
            assert x[u] in (4, 6) and x[v] == 0 and control["stock_charge"] == 0
            y = bytearray(x)
            links = field.copy()
            route = list(pairwise(path))
            for i, j in route + route[:-1][::-1]:
                assert j in g[i]
                links[min(i, j), max(i, j)] += (
                    d * (Q[y[j]] - Q[y[i]]) * (1 if i < j else -1)
                )
                y[i], y[j] = y[j], y[i]
            assert links == field and y[u] == 0 and y[v] == x[u]
            assert all(y[i] == z for i, z in enumerate(x) if i not in (u, v))
            reach = nx.node_connected_component(
                g.subgraph([i for i, z in enumerate(y) if z in CORE | {0}]), colours[0]
            )
            a, b, L, R = control["placement"]
            sites = set(a + b)
            assert sites <= reach and len(sites) == 9
            assert {
                frozenset(part) for part in nx.connected_components(g.subgraph(sites))
            } == {frozenset(a), frozenset(b)}
            q = background.copy()
            for locations, items in ((a, L), (b, R)):
                assert sorted(k for _, k in items) in ([1, 1, 1], [-3, 1, 1, 1])
                assert len({i for i, _ in items}) == len(items)
                for i, k in items:
                    assert i in locations
                    q[i] = k
            assert energy(q) == int(control["change"]) < 0
        else:
            assert energy(q) <= 0
    assert len(receipt["records"]) == 416 and len(results) == 7
    print(
        "Verified 409 nonpositive trials, seven positive endpoint floors and seven mobile controls."
    )
    print(results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", required=True, type=Path)
    verify(cli.parse_args().archive)
