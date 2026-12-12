"""Closed comparisons on the two releases with the same weak inventory."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace

import networkx as nx
import numpy as np

from ...row_13.uniform_release import measure as release
from ...row_13.uniform_source import measure as source
from ..neutral_landmark.measure import INDEX, MANIFEST, read_words
from .centres import centres, corners
from .closing import closing
from .floor import compare
from .pulses import pulses

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
require = release.require


def chart(sphere, fixed):
    with np.load(sphere) as z:
        nb, rows = z["neighbors"].tolist(), z["primary_rows"]
    accepts = [
        {v for pin, v in enumerate(row) if int(rows[u, 7]) & (1 << pin)}
        for u, row in enumerate(nb)
    ]
    g = nx.Graph()
    g.add_nodes_from(range(len(nb)))
    g.add_edges_from((u, v) for u in g for v in accepts[u] if u in accepts[v])
    require(
        len(g) == 80 and g.number_of_edges() == 105 and nx.is_connected(g),
        "Full reciprocal graph",
    )
    C = np.zeros((105, 27), dtype=int)
    D = np.zeros((80, 105), dtype=int)
    for i, (u, v) in enumerate(sorted(g.edges)):
        a, b = fixed["sides_by_sorted_link"][i]
        C[i, a] += 1
        C[i, b] -= 1
        D[u, i], D[v, i] = 1, -1
    require(not np.any(D @ C), "Closed faces")
    c = SimpleNamespace(C=C, D=D, area=np.array([F(n, 6) for n in fixed["corners"]]))
    return g, c, corners(nb, g, c)


def replay(c, station, tree, pre, post):
    opening = station.q[list(release.OLD)]
    first = opening @ release.columns(station.graph, tree, release.OLD)
    arrival = release.columns(station.graph, tree, release.END)
    inputs = np.vstack((np.zeros(10, dtype=int), np.eye(10, dtype=int)))
    E, B = release.launch(c, opening, inputs, inputs @ arrival - first, pre, post)
    return station.base + E[0], E[1:] - E[0], B[0], B[1:] - B[0]


def fields(c, m, response, q, saved):
    a, e, b, h = response
    post = np.zeros((len(q), len(m.graph)), dtype=object)
    post[:, saved["layout"]] = q
    E, B = a + post[:, release.END] @ e, b + post[:, release.END] @ h
    G = (post @ m.exact @ c.D) * F(1, m.den)
    require(
        np.array_equal(E @ c.D.T, post)
        and np.array_equal(G @ c.D.T, post)
        and not np.any(G @ c.C),
        "All cuts and gradient",
    )
    Z = E - G
    excess = (Z**2).sum(1) + B**2 @ c.area - ((Z @ c.C) * B).sum(1) * F(1, 3)
    base = sum((G**2).sum(1)) / (18 * len(q))
    require(
        base == F(saved["minimum_gradient"])
        and base + sum(excess) / (18 * len(q)) == F(saved["released_work"])
        and min(excess) >= 0
        and max(excess) <= F(saved["uniform_residual_upper"]) ** 2
        and sha256(repr(list(excess)).encode()).hexdigest() == saved["all_history_costs_sha256"],
        "Exact release history and full work",
    )
    return E, B, G, excess


def run(archive=None, ldc=None):
    hashes = {}

    def take(path):
        data = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = sha256(data).hexdigest()
        return data

    def get(path):
        return json.loads(take(path))

    for name in ("DESIGN.md", "EXTENSION.md"):
        take(HERE / name)
    meta = get(ROOT / "runs/manifest.json")
    require(hashes["runs/manifest.json"] == INDEX, "Run manifest")
    row = next(r for r in meta["runs"] if r["level"] == 1)
    sphere = ROOT / "runs" / row["archive"]
    take(sphere)
    data = release.native_columns(ldc)
    original = get(source.HERE / "readings.json")
    saved = get(release.HERE / "readings.json")
    detector = get(release.HERE.parent / "contrast_floor/readings.json")
    word = get(release.HERE / "word.json")
    for block in original, saved, detector:
        require(
            meta["release"] == block["release"] == "20261203-electric-seams-v1"
            and block["level1_manifest_sha256"] == MANIFEST
            and block["sphere_sha256"]
            == row["archive_sha256"]
            == hashes["runs/" + row["archive"]]
            and block["wasm_sha256"] == data["wasm_sha256"],
            "Source identity",
        )
    require(
        original["reader_sha256"] == saved["reader_sha256"] == data["reader_sha256"]
        and tuple(word["addresses"]) == release.END
        and detector["closing_sha256"] == hashes["openwave/row_13/uniform_release/word.json"],
        "Collider and release columns",
    )
    g, c, T = chart(sphere, get(HERE.parent / "paired_work/full.json")["chart"])
    if archive:
        require(sorted(release.enrollment(archive).edges) == sorted(g.edges), "Enrolment")
        mounted = release.Calendar(g, archive)
        for key in ("C", "D", "area"):
            require(np.array_equal(getattr(mounted, key), getattr(c, key)), "Native chart")
    m = release.Meter(g)
    distance = np.array([[ds[v] for v in g] for _, ds in nx.all_pairs_shortest_path_length(g)])
    raw = get(release.HERE.parent / "gradient_release/impulses.json")
    pre, post = np.array(raw["impulses"]) @ c.C.T, np.array(word["post"]) @ c.C.T
    station = source.Direct(g, m, data, source.HOST, (0, 9))
    words = source.build(station)
    tree = source.spanning(station)
    require(nx.utils.graphs_equal(tree, release.opening_tree(g)), "Delivery tree")
    response = replay(c, station, tree, pre, post)
    records = []
    for k, name in enumerate(("neutral", "positive")):
        sites = original[name]["sites"]
        delivered = source.move(station, words, sites, tree)
        _, charges = read_words(station, delivered, sites, c.D, source.Q, original[name])
        q = release.template().astype(object)
        q = np.where(q == 1, 1, -3 - q)
        for sector in (0, 1):
            x = release.template().astype(object) if sector else q
            require(
                Counter(map(tuple, charges[charges[:, -1] == -3 * sector]))
                == Counter({tuple(v): 48 for v in x}),
                "Every prepared arm",
            )
            entry = saved["outcomes"][2 * k + sector]
            require(entry["layout"] == sites and entry["charge"] == sector, "Identified probe")
            E, B, G, excess = fields(c, m, response, x, entry)
            if sector == 0:
                effective = E - (B @ c.C.T) * F(1, 6)
                exposure = pulses(g, m, distance, entry, q, effective, excess)
                aperture = centres(sites, q, c, T, E, B, G, excess, distance)
                guided = closing(
                    c,
                    g,
                    tree,
                    E,
                    B,
                    q,
                    m.exact[list(release.END)] @ c.D * F(1, m.den),
                    post,
                    saved["outcomes"][2 * k : 2 * k + 2],
                    detector,
                )
                records.append(
                    {"transfers": exposure, "apertures": aperture, "closing_control": guided}
                )
    bounds = compare(m, distance, saved["outcomes"], detector)
    return {
        "release": meta["release"],
        "level1_manifest_sha256": MANIFEST,
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "inputs": hashes,
        "releases": records,
        "mobile_positive": bounds,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--ldc", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run(args.archive, args.ldc)
    saved = HERE / "readings.json"
    payload = json.dumps(result, default=str, indent=2) + "\n"
    if args.create:
        with saved.open("x") as out:
            out.write(payload)
    require(payload == saved.read_text(), "Changed receipts")
    for block in result["releases"]:
        x = block["transfers"]
        print(
            "probe",
            x["probe"],
            "separated endpoint",
            float(
                x["separate_cuts"]["arbitrary_timing_endpoint_bound"][
                    "destination_and_lower_feedback"
                ]
            ),
            "energy centres",
            block["apertures"]["all_wait_through_one"],
        )
    for block in result["mobile_positive"]:
        print(
            "distance",
            block["minimum_distance"],
            "any placement",
            float(block["signal_bounds"][0]["lower_work"]),
        )
