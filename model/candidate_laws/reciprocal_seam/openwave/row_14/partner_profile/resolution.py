"""Compare two spatial resolutions at each of two fixed sets of anchors."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx

from .measure import AB, connected, require, signs

HERE = Path(__file__).resolve().parent


def classify(m):
    """Quadratic form on (u, v, -u-v) over the real or complex numbers."""
    a, b, c = m
    aa, bb, ab = a + c, b + c, c
    psd = aa >= 0 and bb >= 0 and aa * bb >= ab * ab
    # Integer witness at each indefinite setting. For a semidefinite
    # matrix with aa>0, complete the square after multiplying by aa.
    if aa < 0:
        ray = (1, 0, -1)
    elif bb < 0:
        ray = (0, 1, -1)
    elif aa > 0:
        ray = (-ab, aa, ab - aa)
    elif ab != 0:
        ray = (-(bb + 1) * ab, 1, (bb + 1) * ab - 1)
    else:
        ray = (1, 0, -1)
    require(
        sum(ray) == 0
        and (sum(x * x * y for x, y in zip(ray, m, strict=True)) >= 0) == psd,
        "Semidefinite test and rational witness",
    )
    return psd, ray


def study(g, layouts):
    d = dict(nx.all_pairs_shortest_path_length(g))
    cases = list(product(("three", "nine"), repeat=2))
    rows = {pair: Counter() for pair in cases}
    witness = {}
    for a, b, c, p in layouts:
        centres = [a, b, c]
        tips = sorted((set(g[a]) | set(g[b]) | set(g[c])) - {a, b, c, p})
        require(len(tips) == 6, "Six colour tips")
        for anchors, source in cases:
            base = centres if anchors == "three" else centres + tips
            values = []
            for minority in centres:
                q = {k: 0 if k == minority else -3 for k in centres}
                if source == "three":
                    q = {k: z + 2 for k, z in q.items()}
                else:
                    q.update(dict.fromkeys(tips, 1))
                require(sum(q.values()) == 0, "Neutral")
                values.append(sum(z * d[x][y] ** 2 for x in base for y, z in q.items()))
            psd, ray = classify(values)
            stats = rows[anchors, source]
            stats["all_layouts"] += 1
            stats["direct_" + signs(values[0] + values[1])] += 1
            stats["permits_negative" if not psd else "excludes_negative"] += 1
            stats["negative_for_some_pairing"] += int(
                min(x + y for x, y in combinations(values, 2)) < 0
            )
            if source == "nine" and not psd and anchors not in witness:
                witness[anchors] = {
                    "ABCP": [a, b, c, p],
                    "moments_times_three_anchor_count": values,
                    "integer_ray": ray,
                }
    return {
        "anchors_then_charge_sites": {"/".join(k): dict(v) for k, v in rows.items()},
        "negative_ray_examples_full_resolution": witness,
    }


def replay():
    raw = (HERE / "readings.json").read_bytes()
    surveys = json.loads(raw)["surveys"]
    graph = nx.Graph()
    graph.add_nodes_from(range(80))
    graph.add_edges_from(surveys["level1"])
    h = nx.Graph(surveys["level202"])
    gates = dict(surveys["exits202"])
    far = [
        t
        for t in connected(h, AB)
        if not any(gates[u] for v in t[:3] for u in [v, *h[v]])
    ]
    result = {
        "readings_sha256": sha256(raw).hexdigest(),
        "design_sha256": sha256((HERE / "RESOLUTION.md").read_bytes()).hexdigest(),
        "level1": study(graph, connected(graph)),
        "level202": study(h, far),
    }
    return json.dumps(result, indent=2) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    text = replay()
    path = HERE / "resolution.json"
    if args.create:
        with path.open("x") as out:
            out.write(text)
    require(path.read_text() == text, "Resolution replay")
    print(text)
