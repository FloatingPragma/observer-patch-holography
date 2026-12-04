"""Audit the four-version central order, its controls, and an independent range test."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path

from .causal import RecordReader, require


HERE = Path(__file__).resolve().parent
SCOPE = HERE.parent / "observer_tests" / "causality"


def read_json(path):
    return json.loads(path.read_bytes())


def closure(edges, events):
    ancestors = {event: set() for event in events}
    incoming = {event: [] for event in events}
    for earlier, later in edges:
        require(later[1] == earlier[1] + 1, "Dependency jumps its version")
        incoming[later].append(earlier)
    for event in sorted(events, key=lambda o: (o[1], o[0])):
        for parent in incoming[event]:
            ancestors[event].update(ancestors[parent] | {parent})
    return {(ancestor, event) for event, preceding in ancestors.items() for ancestor in preceding}


def interval(events, relation, first, last):
    return {event for event in events if (event == first or (first, event) in relation)
            and (event == last or (event, last) in relation)}


def product(reader, span, ordering):
    """Recompute snapshots with distinct provenance attributions."""
    ball = reader.ball(reader.centre, span)
    snapshots = {i: {i} for i in ball}
    events = {(reader.key(i), 0) for i in ball}
    edges = set()
    central_reads = [sorted(reader.key(i) for i in snapshots[reader.centre])]
    for version in range(1, span+1):
        following = {}
        for i in ball:
            if ball[i] + version > span:
                continue
            event = (reader.key(i), version)
            events.add(event)
            edges.add(((event[0], version-1), event))
            old = snapshots[i]
            new = set(old)
            for slot, peer in sorted(reader.neighbors(i).items(), reverse=(ordering == "reverse")):
                if snapshots[peer] - (old if ordering == "all_fresh" else new):
                    edges.add(((reader.key(peer), version-1), event))
                new.update(snapshots[peer])
            require(new != old, "Unproductive local snapshot in the test cone")
            following[i] = new
        snapshots = following
        central_reads.append(sorted(reader.key(i) for i in snapshots[reader.centre]))
    return events, edges, central_reads


def consult(reader, span):
    """Independently compute readiness relations by shortest enrolled walks."""
    radial = reader.ball(reader.centre, span//2)
    events = {(reader.key(owner), version)
              for owner, distance in radial.items() for version in range(distance, span-distance+1)}
    distances = {reader.key(owner): {reader.key(i): d for i, d in reader.ball(owner, span).items()}
                 for owner in radial}
    relation = {(a, b) for a in events for b in events if a[1] < b[1]
                and distances[a[0]].get(b[0], span+1) <= b[1]-a[1]}
    return events, relation


def statistics(events, ordered, home):
    choices = len(events)
    relations = {(a, b) for a, b in ordered if a in events and b in events}
    inner = events - {min(events, key=lambda x: x[1]), max(events, key=lambda x: x[1])}
    middle_chain_counts = []
    dp = {event: 1 for event in inner}
    for _ in range(1, 5):
        middle_chain_counts.append(sum(dp.values()))
        dp = {end: sum(count for start, count in dp.items() if (start, end) in relations)
              for end in inner}
    width_set = next(group for size in range(choices, 0, -1)
                     for group in combinations(sorted(events), size)
                     if all((a, b) not in relations and (b, a) not in relations
                            for a, b in combinations(group, 2)))
    first, last = min(events, key=lambda p: p[1]), max(events, key=lambda p: p[1])
    alternative = []
    for event in sorted(inner):
        left = len(interval(events, relations, first, event))
        right = len(interval(events, relations, event, last))
        alternative.append([list(event), left, right])
    centred = next((left, right) for (owner, version), left, right in alternative
                   if owner == home and version == 2)
    return {"event_count": choices, "stations": len({o for o, _ in events}),
            "events_by_version": sorted(Counter(t for _, t in events).items()),
            "closed_comparable_pairs": len(relations), "closed_total_pairs": comb(choices, 2),
            "interior_chain_counts_sizes_1_to_4": middle_chain_counts,
            "interior_total_unordered_sets_sizes_1_to_4": [comb(len(inner), n) for n in range(1, 5)],
            "width": len(width_set), "one_maximal_width_witness": width_set,
            "central_midpoint_closed_subinterval_sizes": centred,
            "interior_midpoint_candidates_best_smaller_closed_size": max(min(a, b) for _, a, b in alternative)}


def det3(a):
    (x, y, z), (u, v, w), (r, s, t) = a
    return x*(v*t-w*s) - y*(u*t-w*r) + z*(u*s-v*r)


def line_obstruction(events, relation, home):
    rank_one = sorted(e for e in events if e[1] == 1)
    require(len(rank_one) == 4 and all((a, b) not in relation for a in rank_one for b in rank_one),
            "The first-version records do not supply the necessary antichain")
    witnesses = []
    for e in rank_one:
        if e[0] == home:
            continue
        later = (e[0], 2)
        previous = {a for a in rank_one if (a, later) in relation}
        require(later in events and previous == {e, (home, 1)}, "Missing two-input obstruction witness")
        witnesses.append((e, (home, 1)))
    fits_line = [p for p in permutations(rank_one) if all(abs(p.index(a)-p.index(b)) == 1 for a, b in witnesses)]
    require(not fits_line, "The necessary one-space-dimensional cone convexity test unexpectedly passes")
    return {"required_adjacent_antichain_pairs": witnesses, "linear_sortings_examined": 24, "passing_sortings": 0}


def placement(records, relation, coordinates):
    """Check all comparisons with exact integer squared intervals."""
    points = dict(zip(records, coordinates, strict=True))
    require(len({tuple(p) for p in points.values()}) == len(points), "Coincident event placements")
    model = set()
    for a, b in combinations(records, 2):
        p, q = points[a], points[b]
        dt = q[0]-p[0]
        dx_squared = sum((x-y)**2 for x, y in zip(p[1:], q[1:], strict=True))
        require(dt*dt != dx_squared, "This order fixture should not require a null-cone convention")
        if dt*dt > dx_squared:
            model.add((a, b) if dt > 0 else (b, a))
    require(model == relation, "A coordinate witness differs from the replay")
    return points


def gram_assay(points, owners):
    positions = [points[(owner, 1)][1:] for owner in owners]
    pairs = {(i, j): sum((x-y)**2 for x, y in zip(positions[i], positions[j], strict=True))
             for i, j in combinations(range(4), 2)}
    squared = [[pairs.get(tuple(sorted((a, b))), 0) for b in range(4)] for a in range(4)]
    gram = [[int((squared[0][i]+squared[0][j]-squared[i][j])//2) for j in range(1, 4)]
            for i in range(1, 4)]
    require(all(2*gram[i-1][j-1] == squared[0][i]+squared[0][j]-squared[i][j]
                for i in range(1, 4) for j in range(1, 4)), "This fixture does not have integer Gram entries")
    determinant = det3(gram)
    lowers = []
    if determinant > 0:
        for lam in range(min(gram[i][i] for i in range(3))):
            a = [[gram[i][j]-(lam if i == j else 0) for j in range(3)] for i in range(3)]
            if a[0][0] > 0 and a[0][0]*a[1][1]-a[0][1]**2 > 0 and det3(a) > 0:
                lowers.append(lam)
    lower = max(lowers) if lowers else None
    return {"squared_distances": squared, "spatial_gram_determinant": determinant,
            "verified_eigenvalue_lower_bound_for_positive_fixture": lower,
            "sufficient_common_absolute_error_bound_on_six_squared_distances": (
                str(Fraction(lower, 4)) if lower is not None else None)}


def calculate(archive):
    report = read_json(HERE / "causal.json")
    older = read_json(SCOPE / "observer-past.json")
    geometry = read_json(SCOPE / "order-geometry.json")
    newest_raw = gzip.decompress((HERE / "causal-order.json.gz").read_bytes())
    require(sha256(newest_raw).hexdigest() == report["productive_order_uncompressed_sha256"],
            "Different published causal export")
    newest = json.loads(newest_raw)
    previous = {tuple((n["owner_offset"], n["version"])) for n in older["display"]["nodes"]}
    names = [(n["owner_offset"], n["version"]) for n in older["display"]["nodes"]]
    previous_edges = {(names[a], names[b]) for a, b in older["display"]["covers"]}
    archives = [RecordReader(archive, radius) for radius in (7904, 3000)]
    home = archives[0].key(archives[0].centre)
    require(newest["run_manifest_sha256"] == archives[0].manifest_digest
            and older["archive_sha256"] == archives[1].receipt["journal_file_sha256"],
            "Input archives do not support the published orders")
    start, end = (home, 0), (home, 4)
    results = {}
    pair_controls = {}
    selected_edges = None
    sources = {}
    for reader in archives:
        menu = {}
        readings = {}
        for rule in ("canonical", "reverse", "all_fresh", "full_consultation"):
            if rule == "full_consultation":
                members, reach = consult(reader, 4)
            else:
                events, edges, readings[rule] = product(reader, 4, rule)
                reach = closure(edges, events)
                members = interval(events, reach, start, end)
                if rule == "canonical":
                    selected = {(a, b) for a, b in edges if a in members and b in members}
                    require(members == previous and selected == previous_edges,
                            "Original nineteen-event fixture differs")
                    selected_edges = selected
            core = {(a, b) for a, b in reach if a in members and b in members}
            menu[rule] = members, core
        first, retained = menu["canonical"]
        require(readings["canonical"] == readings["reverse"] == readings["all_fresh"],
                "Changing attribution unexpectedly changes the known source sets")
        for rule, (members, core) in menu.items():
            pair_controls[rule] = {"added_events": sorted(members-first), "dropped_events": sorted(first-members),
                                   "added_comparisons": sorted(core-retained), "dropped_comparisons": sorted(retained-core)}
        results[reader.name] = menu
        sources[reader.name] = readings["canonical"]
    require(results[archives[0].name] == results[archives[1].name]
            and sources[archives[0].name] == sources[archives[1].name], "Nested replay controls disagree")
    names_new = [tuple(e) for e in newest["events_owner_offset_and_journal_version"]]
    restricted = {(names_new[a], names_new[b]) for a, b in newest["covering_edges_earlier_later_ids"]
                  if names_new[a] in first and names_new[b] in first}
    require(restricted == selected_edges, "Released long causal order differs on the small interval")
    require([list(n) for n in names] == geometry["events_in_coordinate_order"], "Placement labels differ")
    planar = geometry["flat_two_space_one_time_coordinates_t_x_y"]
    moved = geometry["nonplanar_order_witness"]
    lifted = [p+[moved["chosen_z_chart_units"] if owner == moved["owner_given_nonzero_z"] else 0]
              for p, (owner, _) in zip(planar, names, strict=True)]
    owners = [home]+sorted(o for o, t in names if t == 1 and o != home)
    return {"release": newest["release"], "centre_offset": home,
            "run_manifest_sha256": {r.name: r.manifest_digest for r in archives},
            "closed_interval_start_end": [start, end], "direct_covers": len(selected_edges),
            "measurements": statistics(first, retained, home), "dependency_controls": pair_controls,
            "one_space_flat_order_obstruction": line_obstruction(first, retained, home),
            "productivity_credit_controls_identical_central_known_origin_counts":
                [len(k) for k in sources[archives[0].name]],
            "range_test_four_stations_home_first": owners,
            "planar_assignment": gram_assay(placement(names, retained, planar), owners),
            "nonplanar_assignment": gram_assay(placement(names, retained, lifted), owners)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "causal-four-step-audit.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(calculate(args.archive), indent=2, allow_nan=False)+"\n"
    if args.verify:
        require(payload == args.output.read_text(), "Audit does not match the deposited result")
    else:
        args.output.write_text(payload)
