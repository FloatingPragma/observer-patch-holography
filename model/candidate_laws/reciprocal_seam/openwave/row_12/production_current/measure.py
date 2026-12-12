"""Predict three arriving charges using weak production and weak contrasts alone."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_13.released_field.complete_sphere import MANIFESTS, enrollment, require
from ..closed_components.measure import RELEASE

HERE = Path(__file__).resolve().parent
SOURCE = ((0, 3, 16), (4, 7, 8), (9, 6, 11))
PROBE = 37
CENTRES = tuple(t[0] for t in SOURCE)
TIPS = tuple(i for t in SOURCE for i in t[1:])
OLD = tuple(i for row in SOURCE for i in row)
ORDERS = list(permutations(range(len(SOURCE))))


def colour_arms():
    eps = np.zeros((3, 3, 3), dtype=int)
    for i, j, k in permutations(range(3)):
        eps[i, j, k] = 1 if (j - i) % 3 == 1 else -1
    v = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    arms = {tuple(int(i) + 1 for i in x): int(v[tuple(x)]) for x in np.argwhere(v)}
    require(
        len(arms) == 48 and set(arms.values()) == {-1, 1}, "Alternating six-tip source"
    )

    def returns(words):
        n = sum(t * t for t in words.values())
        odds = {}
        for i, j in combinations(range(len(TIPS)), 2):
            overlap = 0
            for w, amplitude in words.items():
                crossed = list(w)
                crossed[i], crossed[j] = crossed[j], crossed[i]
                overlap += amplitude * words.get(tuple(crossed), 0)
            odds[TIPS[i], TIPS[j]] = F(n - overlap, 2 * n)
        return odds

    odd = returns(arms)
    certain = [p for p, m in odd.items() if m == 1]
    require(
        Counter(odd.values()) == {F(1): 3, F(1, 2): 12}
        and certain == [s[1:] for s in SOURCE],
        "Identify the pairs",
    )
    # An incoherent copy of all 48 words has identical electric shifts.
    classical = [sum(w[i] != w[j] for w in arms) for i, j in combinations(range(6), 2)]
    require(max(classical) <= len(arms), "Incoherent odd return at most one half")
    return arms, certain, max(F(x, 2 * len(arms)) for x in classical)


def geometry(graph, pairs):
    for row, pair in zip(SOURCE, pairs, strict=True):
        require(
            set(graph[pair[0]]) & set(graph[pair[1]]) == {row[0]}, "Centre ambiguity"
        )
    full = (*OLD, PROBE)
    template = graph.subgraph(full)
    require(
        nx.is_connected(graph.subgraph(OLD))
        and set(graph[PROBE]) & set(OLD) == {CENTRES[-1]},
        "Connected core",
    )
    # Choose a distant copy by graph only. Require the same degrees within
    # the selected shape and the same incoming strict seams.
    outside = graph.subgraph(set(graph) - set(full))
    distance = nx.multi_source_dijkstra_path_length(graph, full)
    candidates = set()
    for mapping in nx.algorithms.isomorphism.GraphMatcher(
        outside, template
    ).subgraph_isomorphisms_iter():
        inv = {v: k for k, v in mapping.items()}
        coords = tuple(inv[i] for i in full)
        if any(
            (set(graph[inv[a]]) & set(graph[inv[b]])) != {inv[c]} for c, a, b in SOURCE
        ):
            continue
        candidates.add(coords)
    require(candidates, "Need a second aperture")
    dest = min(candidates, key=lambda r: (-min(distance[x] for x in r), r))
    # Include both birth edges. Tree paths allow raw currents to telescope,
    # independently of the charge of a returning intermediate.
    tree = nx.Graph()
    tree.add_nodes_from(graph)
    for a, b in [(0, 4), (9, 37), *sorted(graph.edges)]:
        if not nx.has_path(tree, a, b):
            tree.add_edge(a, b)
    require(nx.is_tree(tree), "Return tree")
    return (
        dest,
        tree,
        {
            "matched_addressings": len(candidates),
            "nearest_distance": min(distance[x] for x in dest),
        },
    )


def routes(graph, tree, new):
    canonical = sorted(tuple(sorted(edge)) for edge in graph.edges)
    index = {
        (x, y): (k, s)
        for k, (a, b) in enumerate(canonical)
        for x, y, s in [(a, b, 1), (b, a, -1)]
    }

    def tour(a, b):
        path = nx.shortest_path(tree, a, b)
        legs = [(i, j, *index[i, j]) for i, j in pairwise(path)]
        return legs + legs[:-1][::-1]

    return (
        index,
        canonical,
        [tour(a, b) for a, b in zip(OLD, new, strict=True)],
        {(i, j): tour(CENTRES[i], CENTRES[j]) for i, j in combinations(range(3), 2)},
    )


def frontiers(graph, index, group):
    return [
        (k, s)
        for a in group
        for b in graph[a]
        if b not in group
        for k, s in [index[a, b]]
    ]


def cut(field, frontier):
    return sum(s * field[k] for k, s in frontier)


def deliver(stocks, field, route, steps):
    for a, b, k, s in route:
        x, y = stocks[a], stocks[b]
        field[k] += s * steps[x][y]
        stocks[a], stocks[b] = y, x


def shifts(native):
    for a, b in product(range(7), repeat=2):
        (term,) = native["exchange"][a][b]
        require(
            (term["left"], term["right"], term["amplitudeHalves"], term["collar"])
            == (b, a, 2, None),
            "Returned native booking",
        )
    return [[c[0]["changeThirds"] for c in row] for row in native["exchange"]]


def programme(archive, ldc):
    graph = enrollment(archive)
    arms, pairs, dephase = colour_arms()
    dest, tree, addresses = geometry(graph, pairs)
    new, spare = dest[:-1], dest[-1]
    index, edges, moves, contrasts = routes(graph, tree, new)
    target = [tuple(new[3 * i : 3 * i + 3]) for i in range(3)]
    origin_cuts = [frontiers(graph, index, s) for s in SOURCE]
    new_cuts = [frontiers(graph, index, s) for s in target]
    full_old = frontiers(graph, index, OLD)
    full_new = frontiers(graph, index, new)
    extra = [str(ldc)] if ldc else []
    # The separate predictor can be run before even loading the colour columns.
    raw = subprocess.check_output(["node", str(HERE / "formation.mjs"), *extra])
    prediction = json.loads(raw)
    unit = prediction["unit"]
    native = json.loads(
        subprocess.check_output(
            [
                "node",
                str(
                    HERE.parents[2]
                    / "particles/standard_model/quark_flavour/columns.mjs"
                ),
                *extra,
            ]
        )
    )
    require(prediction["wasm_sha256"] == native["wasm_sha256"], "Same kernel")
    steps = shifts(native)
    reports = []
    counts = Counter()
    seed = hashlib.sha256()
    for arm in prediction["alternatives"]:
        pos = (arm["first"], arm["second"])
        blank = not pos[1]
        expected = [F(x, arm["denominator"]) for x in arm["numerators"]]
        current = F(arm["total"], unit)
        require(sum(expected) == current, "Formation sum")
        open_field = [0] * len(edges)
        template = [0] * len(graph)
        coeff = 1
        for j, (a, b) in enumerate([(0, 4), (9, PROBE)]):
            x, y = (0, 6) if pos[j] else (6, 0)
            (match,) = [
                term
                for term in native["repair"][x][y]
                if term["coin"] == arm["coins"][j]
                and term["left"] == arm["labels"][2 * j]
            ]
            template[a], template[b] = match["left"], match["right"]
            coeff *= match["amplitudeHalves"]
            require(match["collar"] == arm["collars"][j], "Strict record")
            k, s = index[a, b]
            open_field[k] += s * match["changeThirds"]
        require(
            coeff == arm["amplitude_quarters"] and template[PROBE] == arm["probe"],
            "Strict sign, pair or probe",
        )
        opening = [F(cut(open_field, c), unit) for c in origin_cuts]
        require(
            cut(open_field, full_old) == arm["total"]
            and [x * unit for x in opening] == arm["opening"],
            "Measured outer and local openings",
        )
        received = None
        for colours, sign in arms.items():
            s0 = template.copy()
            for site, x in zip(TIPS, colours, strict=True):
                s0[site] = x
            for (i, j), trial in contrasts.items():
                s, f = s0.copy(), open_field.copy()
                deliver(s, f, trial, steps)
                measured = F(
                    cut(f, origin_cuts[j]) - cut(open_field, origin_cuts[j]), unit
                )
                require(
                    measured == expected[i] - expected[j]
                    and cut(f, full_old) == arm["total"],
                    "Held contrast on the path",
                )
                deliver(s, f, trial, steps)
                require(s == s0 and f == open_field, "Contrast inverse")
                counts["centre_contrasts"] += 1
            saved = None
            for order in ORDERS:
                s, f = s0.copy(), open_field.copy()
                packet = [None] * 3
                for j in order:
                    for trip in moves[3 * j : 3 * j + 3]:
                        deliver(s, f, trip, steps)
                    packet[j] = cut(f, new_cuts[j])
                    require(
                        sum(x for x in packet if x is not None) == cut(f, full_new),
                        "Partial arrival",
                    )
                require(
                    all(s[site] == 0 for site in OLD)
                    and all(s[i] == s0[j] for i, j in zip(new, OLD, strict=True))
                    and s[PROBE] == template[PROBE],
                    "Displaced region",
                )
                d = tuple(F(x, unit) for x in packet)
                left = F(cut(f, full_old), unit)
                local_left = tuple(F(cut(f, t), unit) for t in origin_cuts)
                require(
                    all(opening[i] - d[i] == local_left[i] for i in range(3))
                    and sum(local_left) == left == current - sum(d),
                    "Vacated regional residues",
                )
                require(
                    (d == tuple(expected)) == blank and left == (0 if blank else -1),
                    "Which zero works",
                )
                require(
                    all(d[i] == expected[i] + F(pos[1], 3) for i in range(3)),
                    "Uniform normalization offset",
                )
                signature = (d, local_left, tuple(f))
                if saved is None:
                    saved = signature
                require(signature == saved, "Delivery order")
                if received is None:
                    received = signature
                require(
                    received == signature, "Colour words must not write distinct fields"
                )
                seed.update(
                    bytes(
                        [
                            pos[0],
                            pos[1],
                            arm["coins"][0],
                            arm["coins"][1],
                            *colours,
                            *order,
                            sign * coeff + 1,
                        ]
                    )
                )
                seed.update(bytes(x + 128 for x in f))
                for j in reversed(order):
                    for trip in moves[3 * j : 3 * j + 3][::-1]:
                        deliver(s, f, trip, steps)
                require((s, f) == (s0, open_field), "Full return of stocks and links")
                counts[
                    "blank_probe_deliveries" if blank else "reverse_probe_deliveries"
                ] += 1
        d, left, f = received
        # A signed field has integral flux around every region whose
        # boundary leaves every nonzero residue on the same side.
        divergence = [0] * len(graph)
        for (a, b), z in zip(edges, f, strict=True):
            divergence[a] += z
            divergence[b] -= z
        require(
            sum(divergence) == 0
            and all(
                z % unit == 0
                for i, z in enumerate(divergence)
                if i not in TIPS and i not in new
            ),
            "Fractional support",
        )
        require(
            sum(d).denominator == 1 and sum(left).denominator == 1, "Whole outer cuts"
        )
        if arm["coins"] == [0, 0]:
            reports.append(
                {
                    "outward_probe_begins": "vacant" if blank else "double",
                    "first_double": 4 if pos[0] else 0,
                    "centre_labels": arm["labels"],
                    "probe_after": arm["probe"],
                    "pulse": str(current),
                    "opening": list(map(str, opening)),
                    "contrasts_raw": arm["contrasts"],
                    "prediction": list(map(str, expected)),
                    "carried": list(map(str, d)),
                    "residual_at_vacated_groups": list(map(str, left)),
                    "residual_total": str(sum(left)),
                    "received_total": str(sum(d)),
                    "ending_nonzero_links": [
                        [a, b, x] for (a, b), x in zip(edges, f, strict=True) if x
                    ],
                }
            )
    return {
        "release": RELEASE,
        "level1_manifest_sha256": MANIFESTS["level1"],
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "weak_forecast_sha256": hashlib.sha256(raw).hexdigest(),
        "predictor_queries": prediction["queries"],
        "unit_raw": unit,
        "heralded_words": len(arms),
        "certain_odd_tip_pairs": pairs,
        "dephased_odd_max": str(dephase),
        "origin": SOURCE,
        "exterior_probe": PROBE,
        "receivers": target,
        "unmoved_spare": spare,
        "geometry": addresses,
        "tree": sorted(tuple(sorted(edge)) for edge in tree.edges),
        "counts": dict(counts),
        "full_delivery_hash": seed.hexdigest(),
        "both_coins_zero": reports,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    record = json.loads(json.dumps(programme(args.archive, args.ldc)))
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2) + "\n")
    else:
        require(record == json.loads(path.read_bytes()), "Changed records")
    print(record["receivers"], record["counts"], record["geometry"])
