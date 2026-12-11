"""Static binding of a three-colour star and of holes in two fixed singlet references."""

import argparse
from copy import copy
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb
import json
from pathlib import Path

import networkx as nx
import numpy as np

from .complete_sphere import (
    HERE,
    MANIFESTS,
    SCALE,
    Meter,
    enrollment,
    quadratics,
    require,
    supports,
)
from .frozen_aperture import Aperture
from ..fragment_threshold import wide_paths


def reference(graph, reverse):
    centres, tips = [], []
    for a in sorted(graph, reverse=reverse):
        neighbours = sorted(graph[a])
        if len(neighbours) == 3 and set([a, *neighbours]).isdisjoint([*centres, *tips]):
            centres.append(a)
            tips.extend(neighbours)
    potential = np.zeros(len(graph), dtype=np.int64)
    potential[centres] = -1
    signed = (
        nx.laplacian_matrix(graph, nodelist=range(len(graph))).toarray() @ potential
    )
    require(
        all(
            signed[i] == (-3 if i in centres else 1 if i in tips else 0) for i in graph
        ),
        "Reference charge",
    )
    return sorted(centres), sorted(tips), potential


def quadratic(m, sites, charges):
    vec = np.array(charges, dtype=object)
    return Fraction(int(vec @ m.exact[np.ix_(sites, sites)] @ vec), 18 * m.den)


def sweep(m, centres, tips, shapes, spectators, nlower):
    triples = np.array(list(combinations(tips, 3)))
    base = quadratics(m.rounded, triples, [-1] * 3)
    reports = {s: {} for s in spectators}
    for plus in combinations(centres, nlower):
        shape = np.array([tuple(sorted([*t, *plus])) in shapes for t in triples])
        qbase = (
            base
            + 9 * sum(m.rounded[i, j] for i in plus for j in plus)
            - 6 * m.rounded[triples][:, :, list(plus)].sum(axis=(1, 2))
        )
        for s in spectators:
            vals = qbase.copy()
            negative = [] if s is None else [s]
            if s is not None:
                vals += (
                    9 * m.rounded[s, s]
                    + 6 * m.rounded[triples, s].sum(axis=1)
                    - 18 * sum(m.rounded[j, s] for j in plus)
                )
            for key, mask in [("connected", shape), ("disconnected", ~shape)]:
                take = np.flatnonzero(mask)
                best = reports[s].setdefault(key, {"count": 0, "best": None})
                best["count"] += len(take)
                if not len(take):
                    continue
                low = int(vals[take].min())
                # L1 at most 12; every rounded matrix entry has error at most 1/2.
                if best["best"] and Fraction(low - 72, 18 * SCALE) > best["best"][0]:
                    continue
                for k in take[vals[take] <= low + 144]:
                    t = tuple(map(int, triples[k]))
                    val = quadratic(
                        m,
                        [*t, *plus, *negative],
                        [-1] * 3 + [3] * nlower + [-3] * len(negative),
                    )
                    candidate = (val, t, plus)
                    if not best["best"] or candidate < best["best"]:
                        best["best"] = candidate
    prepared = {}
    for s, table in reports.items():
        results = {}
        for name, arm in table.items():
            require(arm["best"] is not None, "No placement of requested connectivity")
            val, t, plus = arm["best"]
            # The cross term with the common initial field is fixed in both arms.
            difference = val - Fraction(nlower, 3)
            actual = Fraction(len(centres), 6) + difference
            nodes = [*t, *plus] + ([] if s is None else [s])
            qs = [-1] * 3 + [3] * nlower + ([] if s is None else [-3])
            background = {i: 1 for i in tips} | {j: -3 for j in centres}
            for i, q in zip(nodes, qs, strict=True):
                background[i] = background.get(i, 0) + q
            direct = quadratic(m, list(background), list(background.values()))
            require(direct == actual, "Actual occupied field cross-term")
            results[name] = {
                "placements": arm["count"],
                "missing_colours": t,
                "missing_lowers": plus,
                "difference_field_work": str(val),
                "actual_field_work": str(actual),
                "change_from_fixed_reference": str(difference),
            }
        gap = table["disconnected"]["best"][0] - table["connected"]["best"][0]
        results["breakup_margin"] = str(gap)
        results["margin_decimal"] = round(float(gap), 10)
        prepared["neutral" if s is None else f"charged at spectator {s}"] = results
    return prepared


def averaged_reference(m, spectators):
    # Average complete balanced single-spectator trials for a material arrangement
    # chosen before the spectator draw. The total of the unbalanced source is +3.
    averaged = copy(m)
    offsets = m.exact[:, spectators].sum(axis=1)
    averaged.exact = (
        len(spectators) * m.exact
        - offsets[:, None]
        - offsets[None, :]
        + sum(m.exact[i, i] for i in spectators)
    )
    averaged.den = len(spectators) * m.den
    averaged.rounded = np.asarray(
        (2 * SCALE * averaged.exact + averaged.den) // (2 * averaged.den),
        dtype=np.int64,
    )
    return averaged


def direct_star(graph, m, daughters):
    minimum = None
    best = None
    count = 0
    for centre in graph:
        triples = np.array(list(combinations([i for i in graph if i != centre], 3)))
        # A lone tip outside the centre neighbourhood already implies the 1/54 bound;
        # the test below exhausts all disconnected supports on the measured sphere.
        connected = {tuple(sorted(x)) for x in daughters if centre in x}
        mask = np.array(
            [tuple(sorted([*triple, centre])) not in connected for triple in triples]
        )
        valid = triples[mask]
        count += len(valid)
        scores = (
            quadratics(m.rounded, valid, [1] * 3)
            + 9 * m.rounded[centre, centre]
            - 6 * m.rounded[valid, centre].sum(axis=1)
        )
        lowest = int(scores.min())
        if minimum is None or Fraction(lowest - 18, 18 * SCALE) <= minimum:
            for k in np.flatnonzero(scores <= lowest + 36):
                t = tuple(map(int, valid[k]))
                value = quadratic(m, [*t, centre], [1, 1, 1, -3])
                if best is None or (value, t, centre) < best:
                    best = value, t, centre
                    minimum = value
    require(
        count == len(graph) * comb(len(graph) - 1, 3) - 4 * len(daughters),
        "Disconnected count",
    )
    c = next(i for i in graph if graph.degree(i) == 3)
    require(m.work((tuple(sorted(graph[c])), (c,))) == Fraction(1, 6), "Star energy")
    require(minimum - Fraction(1, 6) >= Fraction(1, 54), "Outside-tip theorem")
    return {
        "first_centre": c,
        "tip_observers": sorted(graph[c]),
        "connected_star_work": "1/6",
        "all_disconnected_placements": count,
        "least_disconnected_work": str(minimum),
        "least_disconnected_tips_and_centre": [best[1], best[2]],
        "exact_breakup_gap": str(minimum - Fraction(1, 6)),
        "independent_fields": [
            m.certificate((tuple(sorted(graph[c])), (c,))),
            m.certificate((best[1], (best[2],))),
        ],
        "gap_decimal": round(float(minimum - Fraction(1, 6)), 10),
        "universal_gap_lower": "1/54",
        "cut_assignments_raw_thirds": [
            [-2 if i == j else 1 for i in range(3)] for j in range(3)
        ],
    }


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    sets = supports(graph, 5)
    shapes = {k: {tuple(row) for row in v} for k, v in sets.items()}
    direct = direct_star(graph, m, shapes[4])
    result = {}
    for order in [False, True]:
        c, t, _ = reference(graph, order)
        vacant = sorted(set(graph) - set(c) - set(t))
        leaves = [x for x in vacant if graph.degree(x) == 1]
        first = c[-1] if order else c[0]
        distance = nx.single_source_shortest_path_length(graph, first)
        remote = min((distance[x], x) for x in vacant if graph.degree(x) == 3)[1]
        result["decreasing" if order else "increasing"] = {
            "centres": c,
            "occupied_colour_tips": t,
            "common_initial_work": str(Fraction(len(c), 6)),
            "spectator_leaves": leaves,
            "three_arm_spectator": remote,
            "all_vacant_spectators": vacant,
            "arms": sweep(m, c, t, shapes[4], [None], 1)
            | sweep(m, c, t, shapes[5], vacant, 2),
        }
        mean = sweep(averaged_reference(m, vacant), c, t, shapes[5], [None], 2)[
            "neutral"
        ]
        for name in ["connected", "disconnected"]:
            item = mean[name]
            values = [
                quadratic(
                    m,
                    [*item["missing_colours"], *item["missing_lowers"], s],
                    [-1] * 3 + [3, 3, -3],
                )
                for s in vacant
            ]
            require(
                sum(values) / len(vacant) == Fraction(item["difference_field_work"]),
                "Mean spectator work",
            )
        result["decreasing" if order else "increasing"][
            "uniform_draw_after_material_selection"
        ] = mean
    paths = json.loads((wide_paths.HERE / "wide-paths.json").read_bytes())["enrollment"]
    aperture = Aperture(archive / "level202-r7904")
    observed = {}
    for label in ["target", "reference"]:
        centre = next(i for i in paths[label] if len(aperture.peers(i)) == 3)
        observed[label] = {
            "centre": centre,
            "three_facing_tips": aperture.peers(centre),
            "static_work": "1/6",
            "all_disconnections_work_at_least": "5/27",
        }
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "level202_manifest_sha256": wide_paths.profile.rings.MANIFEST,
        "protocol_sha256": sha256((HERE / "HOLES.md").read_bytes()).hexdigest(),
        "direct_star": direct,
        "level202_three_arm_witnesses": observed,
        "fixed_material_references": result,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", required=True, type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = json.loads(json.dumps(run(args.archive)))
    path = HERE / "hole-stars.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(path.read_bytes()), "Star or hole readings differ")
    print(data["direct_star"])
    for k, r in data["fixed_material_references"].items():
        print(k, {q: v["margin_decimal"] for q, v in r["arms"].items()})
