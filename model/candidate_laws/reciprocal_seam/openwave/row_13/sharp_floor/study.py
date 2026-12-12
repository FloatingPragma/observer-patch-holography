"""Sharp charge, colour and work tests. No material interaction is added."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

from ..bounded_drive import drive
from ..local_response.study import apertures
from .dipole import resistance, visitor

HERE = Path(__file__).resolve().parent
PROBE = 38
START = (0, 3, 16, 9, 6, 37, 8, 4, 11)
CHARGE = (-3, 1, 1, -3, 1, 1, 0, 1, 1)


def search(g, m, triples, dist):
    assert len(g) == 80 and len(triples) == 183
    assert max(map(abs, m.exact.ravel())) < 10**24
    data = [*m.exact.ravel(), *dist.ravel(), *sum(triples, ())]
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "floor"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", HERE / "floor.cpp", "-o", binary], check=True
        )
        return subprocess.check_output(
            [binary], input=" ".join(map(str, data)), text=True
        )


def decode(t, indices):
    return [[t[j // 3][k] for k in [j % 3, (j + 1) % 3, (j + 2) % 3]] for j in indices]


def check(g, m, t, dist, row):
    s, parts, d, p, num, *ijk = row
    groups = decode(t, ijk)
    sites = sum(groups, [])
    assert len(set(sites + [p])) == 10
    assert min(dist[p, sites]) == d
    assert nx.number_connected_components(g.subgraph(sites)) == parts
    q = np.array(([0, 1, 1] * 2 + [-3, 1, 1, -3]) if s else [*CHARGE, 0], dtype=object)
    assert q.sum() == 0
    h = m.exact[np.ix_(sites + [p], sites + [p])]
    assert q @ h @ q == num
    return {
        "groups_weak_first": groups,
        "probe": p,
        "distance": d,
        "numerator": str(num),
        "work": num / (18 * m.den),
    }


def floors(g, m, t, dist, raw):
    head, *lines = raw.splitlines()
    counts = list(map(int, head.split()))
    assert sum(counts) == 786225 * 81
    records = {}
    for line in lines:
        row = list(map(int, line.split()))
        key = tuple(row[:4])
        assert key not in records
        records[key] = check(g, m, t, dist, row)
    out = {
        "cores_per_sign": counts,
        "placements_per_sign": sum(counts) * 71,
        "raw_sha256": sha256(raw.encode()).hexdigest(),
        "witnesses_checked": len(records),
        "work_denominator": str(18 * m.den),
    }
    # Minima with an exclusion radius. Compare the same probe station separately.
    for s, name in enumerate(("neutral", "positive")):
        by_distance = []
        candidates = {}
        for r in range(int(dist.max()), 0, -1):
            for k in (1, 2, 3):
                for p in range(80):
                    x = records.get((s, k, r, p))
                    if x and (
                        (k, p) not in candidates
                        or int(x["numerator"]) <= int(candidates[k, p]["numerator"])
                    ):
                        candidates[k, p] = x
            if not candidates:
                continue
            prices = []
            for k in (1, 2, 3):
                items = [x for (j, p), x in candidates.items() if k == j]
                prices.append(
                    min(items, key=lambda a: int(a["numerator"]), default=None)
                )
            diff = Counter()
            for p in range(80):
                if all((k, p) in candidates for k in (1, 2, 3)):
                    a, b, c = [int(candidates[k, p]["numerator"]) for k in (1, 2, 3)]
                    diff[
                        "cheaper"
                        if a < min(b, c)
                        else "tie"
                        if a == min(b, c)
                        else "dearer"
                    ] += 1
            by_distance.append(
                {
                    "min_steps": r,
                    "components": prices,
                    "same_probe": [diff["cheaper"], diff["tie"], diff["dearer"]],
                }
            )
        out[name] = by_distance[::-1]
    return out


def stars(g):
    """Enumerate the equality cases independently of the price search."""
    triples = list(map(frozenset, apertures(g)))
    for i, j in combinations(sorted(x for x in g if g.degree[x] == 3), 2):
        tips = set(g[i]) | set(g[j])
        core = tips | {i, j}
        if len(core) != 8:
            continue
        pair_sets = [
            [r for r in triples if owner in r and len(r & tips) == 2]
            for owner in (i, j)
        ]
        for a, b, c in product(
            *pair_sets,
            [r for r in triples if len(r & tips) == 2 and r.isdisjoint({i, j})],
        ):
            if len(a | b | c) != 9:
                continue
            (u,) = c - tips
            vac = nx.node_connected_component(g.subgraph(set(g) - core), u)
            escape = any(not nx.is_connected(g.subgraph(core | {w})) for w in vac)
            yield (
                i,
                j,
                u,
                escape,
                len(vac),
                [i, *sorted(a - {i}), j, *sorted(b - {j}), u, *sorted(c - {u})],
            )


def path(g, start, word, probe=PROBE):
    """Replay every booking in a single block on a stationary launch."""
    labels = list(range(80))
    centres = {start[0], start[3]}
    edge_list = sorted(g.edges)
    flux = [int(j in centres) - int(i in centres) for i, j in edge_list]
    charge = dict(zip(start, CHARGE, strict=True))
    readings = []
    for u, v in word:
        a, b = sorted((u, v))
        flux[edge_list.index((a, b))] += charge.get(labels[b], 0) - charge.get(
            labels[a], 0
        )
        labels[a], labels[b] = labels[b], labels[a]
        occ = [labels.index(t) for t in start]
        assert labels[probe] == probe
        readings.append(
            [sum(e * e for e in flux), nx.number_connected_components(g.subgraph(occ))]
        )
    return {
        "edges": word,
        "work_times_18_and_parts": readings,
        "final_slots": [labels.index(t) for t in start],
        "final_flux": [
            [a, b, e] for (a, b), e in zip(edge_list, flux, strict=True) if e
        ],
    }


def releases(g, dist):
    rows = list(stars(g))
    keys = {(i, j, u) for i, j, u, *_ in rows}
    pinned = [z for z in rows if not z[3]]
    assert all(z[4] == 1 for z in pinned)
    trapped = {(i, j, u) for i, j, u, *_ in pinned}
    alt = (0, 3, 16, 9, 11, 37, 7, 4, 6)
    assert list(START) in [a[-1] for a in pinned] and set(alt) in [
        set(a[-1]) for a in rows if a[3]
    ]
    assert min(dist[PROBE, list(set(START) | set(alt))]) >= 2
    leak = path(g, alt, [(7, 5)])
    through = path(g, START, [(4, 7), (4, 8), (4, 7), (7, 5)])
    assert leak["work_times_18_and_parts"] == [[6, 3]]
    assert through["work_times_18_and_parts"][-1] == [6, 3]
    assert through["final_flux"] == leak["final_flux"]
    assert max(a for a, _ in through["work_times_18_and_parts"]) == 7
    return {
        "groupings": len(rows),
        "pinned": len(pinned),
        "occupancies": len(keys),
        "pinned_occupancies": len(trapped),
        "charge_maps": len({(i, j) for i, j, u in keys}),
        "both_behaviours": len(
            {(i, j) for i, j, u in trapped} & {(i, j) for i, j, u in keys - trapped}
        ),
        "probe": PROBE,
        "pinned_launch": START,
        "unlocked_launch": alt,
        "pinned_exit": through,
        "unlocked_exit": leak,
    }


def move(g, dist):
    """One tree holds both sets of spokes, so every intermediate current is exact."""
    graph = g.copy()
    graph.remove_node(PROBE)
    edges = sorted(g.edges)
    trials = []
    for i, j, u, escape, _, end in stars(g):
        if escape or set(end) & set(START) or min(dist[PROBE, end]) < 2:
            continue
        tree = nx.Graph()
        tree.add_edges_from((a, b) for a, b in edges if {a, b} & {0, 9, i, j})
        assert nx.is_forest(tree)
        tree.add_nodes_from(sorted(graph))
        for a, b in sorted(graph.edges):
            if not nx.has_path(tree, a, b):
                tree.add_edge(a, b)
        if not nx.is_connected(tree):
            continue
        _, indices = drive.d.transfer(edges, tree, START, end)
        route = path(g, START, [edges[k] for k in indices])
        assert route["final_slots"] == end
        assert route["work_times_18_and_parts"][-1] == [6, 1]
        trials.append(route)
    return min(
        trials,
        key=lambda z: (
            max(a for a, _ in z["work_times_18_and_parts"]),
            len(z["edges"]),
        ),
    )


def compute(mounted=False):
    data, g, _, m, _, _ = drive.setup(mounted)
    t = apertures(g)
    dist = np.asarray(
        nx.floyd_warshall_numpy(g, nodelist=list(range(80)), weight=None), int
    )
    raw = search(g, m, t, dist)
    table = floors(g, m, t, dist, raw)
    return {
        "release": data["release"],
        "manifest_sha256": data["level1_manifest_sha256"],
        "archive_sha256": data["sphere_sha256"],
        "stationary": table,
        "dipole": resistance(g, m, table, dist),
        "visitor": visitor(g, m, table),
        "neutral": releases(g, dist),
        "transfer": move(g, dist),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mounted", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = compute(args.mounted)
    file = HERE / "result.json"
    payload = json.dumps(result, indent=2) + "\n"
    if args.write:
        file.write_text(payload)
    assert file.read_text() == payload
    print(result["stationary"]["raw_sha256"])


if __name__ == "__main__":
    main()
