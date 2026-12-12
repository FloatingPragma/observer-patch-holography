"""Price every loss of a local link between three intact charged apertures."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from types import SimpleNamespace

import networkx as nx
import numpy as np
import sympy as sp

from ..coherent_exit.overlap.pairs import chart
from ..coherent_exit.support import (
    MANIFEST,
    Meter,
    kernel,
    require,
    sharp_words,
    source,
)
from ..contrast_floor.measure import spectrum

HERE = Path(__file__).resolve().parent
RAW = HERE / "receipt.json"
LAUNCH = HERE.parent / "uniform_release/readings.json"
SENSITIVITY = F(1, 200)
CHECK_TO = F(11, 2000)
WIDTH, TIMES = 24, 10
LEAK = 3 * F(6, WIDTH) ** TIMES
TOLERANCE = F(1, 20000)
KEYS = ["neutral", "positive"]


def chart_bound(g, m):
    C, k = chart(g)
    D = np.array(
        [[int(i == a) - int(i == b) for a, b in sorted(g.edges)] for i in g],
        dtype=object,
    )
    L = D @ D.T
    require(
        np.array_equal(L[1:, 1:] @ m.exact[1:, 1:], m.den * np.eye(79, dtype=object))
        and m.den > 0,
        "grounded inverse",
    )
    require(
        sp.Matrix(C).rank() == 26 and not np.any(D @ C) and C.shape == (105, 27),
        "gradient complement",
    )
    spectrum(SimpleNamespace(area=[F(x, 6) for x in k], C=C))
    require(LEAK < F(3, 10**6), "window")


def apertures(g):
    triples = sorted(
        {tuple(sorted((x, y, z))) for x in g for y, z in combinations(g[x], 2)}
    )
    require(
        len(triples) == 183
        and all(g.subgraph(t).number_of_edges() == 2 for t in triples),
        "apertures",
    )
    return triples


def interaction(g, m, triples):
    """Numerators on the common denominator m.den. Rows send, columns listen."""
    t = np.array(triples)
    a, b = np.array(sorted(g.edges)).T
    # Voltage response on each seam to the three endpoint choices.
    drop = m.exact[t[:, :, None], a] - m.exact[t[:, :, None], b]
    per_link = drop.max(axis=1) - drop.min(axis=1)
    incoming = []
    internal = []
    for z in triples:
        left, right = np.isin(a, z), np.isin(b, z)
        incoming.append(per_link[:, left | right].max(axis=1))
        G = m.exact[np.ix_(t.ravel(), z)].reshape(len(t), 3, 3)
        d = G[:, :, None, :] - G[:, None, :, :]
        internal.append((d.max(axis=3) - d.min(axis=3)).max(axis=(1, 2)))
    heard = np.array(incoming).T
    internal = np.array(internal)
    require(np.array_equal(internal, internal.T), "internal reciprocity")
    return np.maximum(np.maximum(heard, heard.T), internal), internal


def blocks(triples, links, den):
    """The middle of three link strengths decides whether a cut is silent."""
    masks = [sum(1 << i for i in t) for t in triples]
    adjacent = [{j for j, y in enumerate(masks) if not (x & y)} for x in masks]
    quiet = [
        {
            j
            for j in js
            if links[i, j] * CHECK_TO.denominator <= CHECK_TO.numerator * den
        }
        for i, js in enumerate(adjacent)
    ]
    count = sum(
        sum(k > j for k in adjacent[i] & adjacent[j])
        for i in range(len(masks))
        for j in adjacent[i]
        if j > i
    )
    # The isolated group i must have two disjoint quiet neighbours.
    candidates = {
        tuple(sorted((i, j, k)))
        for i, js in enumerate(quiet)
        for j, k in combinations(js, 2)
        if k in adjacent[j]
    }
    hits = []
    for ranks in candidates:
        values = sorted(links[i, j] for i, j in combinations(ranks, 2))
        hits.append((F(values[1], den), ranks))
    return count, sorted(hits)


def price(m, groups, charged):
    """Minimize all 81 assignments and all 71 spectator positions exactly."""
    sites = sum(groups, ())
    choices = sorted(set(range(80)) - set(sites))
    q = np.array(list(sharp_words(charged)), dtype=object)
    v = q[:, :9]
    G = m.exact
    core = np.sum((v @ G[np.ix_(sites, sites)]) * v, axis=1)
    ext = G.diagonal()[choices]
    cross = v @ G[np.ix_(sites, choices)]
    cost = core[:, None] + charged * (9 * ext - 6 * cross)
    i, j = map(int, np.unravel_index(cost.argmin(), cost.shape))
    word = q[i].tolist()
    probe = choices[j]
    value = F(cost[i, j], 18 * m.den)
    players = sites + (probe,)
    check = m.work(
        tuple(
            tuple(s for s, x in zip(players, word, strict=True) if x == charge)
            for charge in [1, -3]
        )
    )
    require(cost.shape == (81, 71) and value == check, "work")
    return dict(work=str(value), word=word, probe=probe)


def strongest(g, m, src, dst):
    """One local choice and one receiver of maximal absolute response."""
    options = []
    for a, b in combinations(src, 2):
        v = m.exact[a] - m.exact[b]
        for x in dst:
            for y in g[x]:
                delta = v[x] - v[y]
                options.append((abs(delta), delta, a, b, x, y))
        for x, y in combinations(dst, 2):
            delta = v[x] - v[y]
            options.append((abs(delta), delta, a, b, x, y))
    _, z, a, b, x, y = max(options)
    tx = nx.shortest_path(g.subgraph(src), a, b)
    rx = [x, y] if g.has_edge(x, y) else nx.shortest_path(g.subgraph(dst), x, y)
    return dict(send=tx, listen=rx, signed=str(F(z, m.den)))


def exchange_controls(m, triples, links, data):
    """A cheap disconnected alternative from the earlier joint-score audit."""
    table = (
        [(9, 37, 78), (10, 36, 74), (6, 7, 20)],
        [(37, 39, 78), (6, 7, 20), (8, 10, 11)],
    )
    values = {}
    for i, key in enumerate(KEYS):
        rows = {}
        sites = data[key]["sites"]
        for label, triple_set in (
            ("launch", [sites[j : j + 3] for j in (0, 3, 6)]),
            ("cheap_joint_control", table[i]),
        ):
            inds = [triples.index(tuple(sorted(t))) for t in triple_set]
            vals = [F(links[a, b], m.den) for a, b in combinations(inds, 2)]
            require(min(vals) > SENSITIVITY, "shared field control")
            rows[label] = dict(groups=triple_set, links=list(map(str, vals)))
        values[key] = rows
    return values


def measure(archive=False):
    data, g = source(archive)
    require(kernel() == 36, "quiet and native exchanges")
    digest = sha256(LAUNCH.read_bytes()).hexdigest()
    require(digest == data["inputs"]["uniform_release/readings.json"], "launch")
    prep = json.loads(LAUNCH.read_bytes())
    m = Meter(g)
    chart_bound(g, m)
    triples = apertures(g)
    links, internal = interaction(g, m, triples)
    total, hits = blocks(triples, links, m.den)
    rows = []
    for z, ranks in hits:
        groups = tuple(triples[i] for i in ranks)
        prices = {key: price(m, groups, s) for s, key in enumerate(KEYS)}
        rows.append(dict(groups=groups, strength=str(z), **prices))
    require(
        len(hits) == 11
        and all(abs(z - SENSITIVITY) > LEAK + TOLERANCE for z, _ in hits)
        and SENSITIVITY + LEAK + TOLERANCE < CHECK_TO,
        "resolution",
    )
    eligible = [i for i, (z, _) in enumerate(hits) if z <= SENSITIVITY]
    require(len(eligible) == 5, "silent cut count")
    limits = {}
    for s, key in enumerate(KEYS):
        row = prep["outcomes"][3 * s]
        sites = data[key]["sites"]
        require(row["layout"] == sites and row["charge"] == s, "release inventory")
        launch_work = F(row["released_work"])
        floor, winner = min((F(rows[i][key]["work"]), i) for i in eligible)
        threshold = min(
            z
            for (z, _), r in zip(hits, rows, strict=True)
            if F(r[key]["work"]) <= launch_work
        )
        residual = F(row["uniform_residual_upper"])
        sharp = []
        for j, word in enumerate(sharp_words(s)):
            q = np.array(word, dtype=object)
            W = F(q @ m.exact[np.ix_(sites, sites)] @ q, 18 * m.den)
            if W + residual**2 / 18 + F(1, 10**6) < floor:
                sharp.append(j)
        require(floor > launch_work and threshold > SENSITIVITY, "no field gap")
        limits[key] = dict(
            launch=str(launch_work),
            cheapest=winner,
            floor=str(floor),
            margin=str(floor - launch_work),
            first_cheap_strength=str(threshold),
            minimum_connected_fraction=str((floor - launch_work) / (floor - F(1, 3))),
            protected_sharp_indices=sharp,
        )
    require(limits["neutral"]["cheapest"] == limits["positive"]["cheapest"], "pilot")
    # The release, weakest silent placement and first cheap placement.
    witnesses = {}
    for key in KEYS:
        sites = data[key]["sites"]
        groups = [tuple(sorted(sites[j : j + 3])) for j in (0, 3, 6)]
        witnesses[key] = [strongest(g, m, a, b) for a, b in combinations(groups, 2)]
    for label, i in (
        ("least_work", limits["neutral"]["cheapest"]),
        (
            "resolution_control",
            min(range(len(rows)), key=lambda j: F(rows[j]["positive"]["work"])),
        ),
    ):
        z, inds = hits[i]
        options = [
            strongest(g, m, triples[a], triples[b])
            for a, b in product(inds, repeat=2)
            if a != b and F(links[a, b], m.den) == z
        ]
        selected = max(options, key=lambda r: abs(F(r["signed"])))
        require(abs(F(selected["signed"])) == z, "weakest cut")
        witnesses[label] = [selected]
    # A bridge-equipped group is silent to internal path voltages in both
    # directions. Its incident seams can still register the other side.
    a = triples.index((0, 12, 16))
    b = triples.index((6, 7, 20))
    require(internal[a, b] == 0 and links[a, b] > SENSITIVITY * m.den, "bridge")
    witnesses["bridge"] = [strongest(g, m, triples[b], triples[a])]
    return dict(
        release=data["release"],
        level1_manifest_sha256=MANIFEST,
        sphere_sha256=data["sphere_sha256"],
        launch_sha256=digest,
        window=[WIDTH, TIMES],
        leak=str(LEAK),
        sensitivity=str(SENSITIVITY),
        additional_error=str(TOLERANCE),
        checked_through=str(CHECK_TO),
        apertures=len(triples),
        placements=total,
        silent=eligible,
        controls=exchange_controls(m, triples, links, data),
        local_readings=witnesses,
        limits=limits,
        frontier=rows,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--create", action="store_true")
    ap.add_argument("--archive", action="store_true")
    args = ap.parse_args()
    result = measure(args.archive)
    packed = json.dumps(result, indent=1) + "\n"
    if args.create:
        with RAW.open("x") as f:
            f.write(packed)
    else:
        require(RAW.read_text() == packed, "receipt mismatch")
    print(result["placements"], "disjoint placements,", len(result["silent"]), "silent")
    for name, r in result["limits"].items():
        print(
            name,
            float(F(r["floor"])),
            float(F(r["margin"])),
            float(F(r["first_cheap_strength"])),
            len(r["protected_sharp_indices"]),
        )
