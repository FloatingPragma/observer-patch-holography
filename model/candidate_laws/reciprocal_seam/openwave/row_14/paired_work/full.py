"""Full centered displacement work, including the two face quadratures."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
ROW13 = HERE.parents[1] / "row_13"
SAVED = HERE / "full.json"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def survey(archive, graph, sphere_hash):
    if not archive:
        return json.loads(SAVED.read_bytes())["chart"]
    from ...row_13.paired_release.audit_controls import chart
    from ...row_13.released_field.complete_sphere import enrollment

    sphere = archive / "level1/level1-seed2026120113.npz"
    check(sha256(sphere.read_bytes()).hexdigest() == sphere_hash, "Chart source")
    check(sorted(enrollment(archive).edges) == sorted(graph.edges), "Enrolment")
    sides, sizes = chart(archive, graph)
    return {
        "corners": sizes,
        "sides_by_sorted_link": [sides[e] for e in sorted(graph.edges)],
    }


def covariance(sector):
    # 27 placements of the weak sites, three choices of minority triple.
    q = np.ones((81, 10), dtype=object)
    q[:, -1] = -3 * sector
    for i, (a, b, c, minority) in enumerate(product(range(3), repeat=4)):
        for j, pos in enumerate([a, b, c]):
            q[i, 3 * j + pos] = -3 * (sector if j == minority else 1 - sector)
    check(not any(q.sum(axis=1)), "Closed cuts")
    return (81 * (q.T @ q) - np.outer(q.sum(axis=0), q.sum(axis=0))) * F(1, 81**2)


def recurrence(graph, assets, tree, word):
    edges = sorted(graph.edges)
    sizes = np.array(assets["corners"], dtype=object)
    C = np.zeros((len(edges), len(sizes)), dtype=object)
    D = np.zeros((80, len(edges)), dtype=object)
    for i, (u, v) in enumerate(edges):
        a, b = assets["sides_by_sorted_link"][i]
        C[i, a] += 1
        C[i, b] -= 1
        D[u, i], D[v, i] = 1, -1
    check(not (D @ C).any() and sum(sizes) == 240 and len(sizes) == 27, "Faces")
    # (L + 11ᵀ)⁻¹ gives the Green form on zero-sum records.
    num, den = DomainMatrix.from_Matrix(sp.Matrix(D @ D.T) + sp.ones(80)).inv_den()
    green = np.array(num.to_Matrix().tolist(), dtype=object) * F(1, int(den))

    addresses = word["addresses"]
    E = np.zeros((10, len(edges)), dtype=object)
    B = np.zeros((10, len(sizes)), dtype=object)
    check(nx.is_tree(tree) and len(tree) == 80 and len(word["post"]) == 11, "Programme")
    for i, k in enumerate(addresses):
        for u, v in pairwise(nx.shortest_path(tree, k, 37)):
            E[i, edges.index(tuple(sorted((u, v))))] = 1 if u < v else -1
    cuts = E @ D.T
    bare = (E @ E.T) * F(1, 18)
    m = lcm(*sizes)
    scale = 1

    def form():
        cross = (E @ C) @ B.T
        return (6 * (E @ E.T) + (B * sizes) @ B.T - cross - cross.T) * F(
            1, 108 * scale**2
        )

    def step():
        # Integer recurrence with a common denominator 3m times the last.
        nonlocal E, B, scale
        advance = 3 * m * B - 6 * (E @ C) * (m // sizes)
        E = 3 * m * E + (advance // 3) @ C.T
        B = advance
        scale *= 3 * m

    for t, faces in enumerate(word["post"]):
        E += scale * (np.array(faces, dtype=object) @ C.T)
        if t != 10:
            step()
    check(np.array_equal(E @ D.T, scale * cuts), "Every electric cut")
    released = form()
    step()
    check(np.array_equal(form(), released), "Conserved work after one free interval")
    return green, bare, released


def run(archive):
    hashes = {}

    def read(path):
        data = path.read_bytes()
        hashes[str(path.relative_to(ROW13.parent))] = sha256(data).hexdigest()
        return json.loads(data)

    graph_data = read(HERE.parent / "partner_profile/readings.json")
    src = read(ROW13 / "uniform_source/readings.json")
    rel = read(ROW13 / "uniform_release/readings.json")
    word = read(ROW13 / "uniform_release/word.json")
    neutral = read(ROW13 / "neutral_floor/readings.json")
    positive = read(ROW13 / "charged_floor/readings.json")
    for data in (graph_data, src, rel, neutral, positive):
        check(data["level1_manifest_sha256"] == MANIFEST, "Release identity")
    check(src["sphere_sha256"] == rel["sphere_sha256"], "Sphere identity")
    graph = nx.Graph()
    graph.add_nodes_from(range(80))
    graph.add_edges_from(graph_data["surveys"]["level1"])
    assets = survey(archive, graph, src["sphere_sha256"])
    green, bare, released = recurrence(graph, assets, nx.Graph(src["tree"]), word)
    covs = [covariance(0), covariance(1)]
    prepared, controls = [], []
    for name in ("neutral", "positive"):
        sites = src[name]["sites"]
        idx = [word["addresses"].index(x) for x in sites]
        W = green[np.ix_(sites, sites)]
        rows = []
        for s, cov in enumerate(covs):
            (line,) = [
                x for x in rel["outcomes"] if x["layout"] == sites and x["charge"] == s
            ]
            base = F((cov * W).sum()) / 18
            full = F((cov * released[np.ix_(idx, idx)]).sum())
            omitted = F((cov * bare[np.ix_(idx, idx)]).sum())
            excess = F(line["released_work"]) - F(line["minimum_gradient"])
            check(0 <= full - base <= excess, "Transverse contribution")
            rows.append({"gradient": base, "full": full, "omitted": omitted})
        diff = {k: rows[0][k] - rows[1][k] for k in rows[0]}
        check(diff["full"] > 0 and diff["omitted"] == F(20, 27), "Gap controls")
        prepared.append(
            {"sites": sites, "neutral_then_positive": rows, "difference": diff}
        )
    for sites in (
        sum(neutral["equal"]["disconnected"]["groups"], []),
        positive["minimum_disconnected"][:9],
    ):
        check(not nx.is_connected(graph.subgraph(sites)), "Disconnected control")
        W = green[np.ix_(sites, sites)]
        values = [F((cov[:9, :9] * W).sum()) / 18 for cov in covs]
        check(values[0] > values[1], "Sign survives disconnection")
        controls.append(
            {
                "sites": sites,
                "gradient_neutral_then_positive": values,
                "difference": values[0] - values[1],
            }
        )
    return {
        "release": rel["release"],
        "level1_manifest_sha256": MANIFEST,
        "sphere_sha256": rel["sphere_sha256"],
        "inputs_sha256": hashes,
        "chart": assets,
        "prepared": prepared,
        "disconnected": controls,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    if args.create and not args.archive:
        cli.error("--create requires the mounted archive")
    results = run(args.archive)
    payload = json.dumps(results, default=str, indent=2) + "\n"
    if args.create:
        with SAVED.open("x") as out:
            out.write(payload)
    check(SAVED.read_text() == payload, "Receipt drift")
    for r in results["prepared"]:
        print(
            "probe", r["sites"][-1], {k: float(v) for k, v in r["difference"].items()}
        )
    for r in results["disconnected"]:
        print("disconnected", r["sites"], float(r["difference"]))
