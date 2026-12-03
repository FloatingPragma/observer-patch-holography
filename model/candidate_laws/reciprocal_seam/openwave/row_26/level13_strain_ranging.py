"""Bounded optical and clock survey of a named source in archived Level 13 material."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...observer_tests.geometry.matched_material_disk import read_shard, verify_file
from .level2_interior_clock import census
from .regional_ranging import shape, tag_instrument

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
OUTPUT = HERE / "level13-strain-ranging.json"
LIMIT = 12
CANDIDATE_RADIUS = 5
HALO = CANDIDATE_RADIUS + 2 * LIMIT + 1


def digest(x):
    return sha256(x).hexdigest()


def patch(graph, rows, center, radius):
    distances = {center: 0}
    frontier = {center}
    for distance in range(1, radius + 1):
        frontier = {
            int(other) for owner in frontier for other in graph[owner]
        } - distances.keys()
        if any(o >= len(rows) for o in frontier):
            raise ValueError("Requested certified halo leaves material shard zero")
        distances.update(dict.fromkeys(frontier, distance))
    ids = sorted(distances)
    local = {owner: i for i, owner in enumerate(ids)}
    peers = np.full((len(ids), 3), -1, dtype="<i4")
    for i, owner in enumerate(ids):
        row = rows[owner]
        enrolled = []
        for slot, other_raw in enumerate(graph[owner]):
            other = int(other_raw)
            if other >= len(rows):
                if distances[owner] != radius:
                    raise ValueError("Unverified interior seam")
                continue
            (back,) = np.flatnonzero(graph[other] == owner)
            word, opposite = int(row[4 + slot]), int(rows[other, 4 + back])
            d = int.from_bytes(row[8 + 2 * slot : 10 + 2 * slot], "little")
            rd = int.from_bytes(rows[other, 8 + 2 * back : 10 + 2 * back], "little")
            mutual = bool((row[7] >> slot) & (rows[other, 7] >> int(back)) & 1)
            if d != rd or (word >> 4) != (opposite >> 4) or mutual != bool(d):
                raise ValueError("Inconsistent reciprocal seam service")
            if mutual:
                if (word & 3) != ((opposite >> 2) & 3) or ((word >> 2) & 3) != (
                    opposite & 3
                ):
                    raise ValueError("Unequal paid-load receipts")
                enrolled.append((d, word & 3))
                if other in local:
                    peers[i, slot] = local[other]
        if distances[owner] < radius and enrolled and min(enrolled)[1] != row[0]:
            raise ValueError("Wrong journal home measurement")
    return ids, local, peers


def prefix(work, exe, local_graph, loads):
    n = len(loads)
    local_graph.tofile(work / "links")
    np.array(loads, dtype="u1").tofile(work / "loads")
    subprocess.run(
        [exe, str(n), work / "links", work / "loads", work / "first"],
        check=True,
        capture_output=True,
    )
    result = np.fromfile(work / "first", dtype="<u2").reshape(n, n)
    result[(result >> 4) > LIMIT] = 65535
    return result


def arm_ranges(local_graph, names, words, center):
    """All reciprocal closed tags start and finish by the last verified local version."""
    close, _ = tag_instrument(local_graph, words)
    origin = names.index(center)
    arrival = {i: int(w) >> 4 for i, w in enumerate(words[:, origin]) if w != 65535}
    candidates = [i for i in sorted(arrival) if arrival[i] <= CANDIDATE_RADIUS]
    anchors = [i for i in candidates if arrival[i] <= 3]
    panels = {}
    for launch in ("version_zero", "source_arrival"):

        def starts(i):
            return arrival[i] if launch == "source_arrival" else 0

        edges = {}
        for i in anchors:
            for j in candidates:
                if i == j or (j in anchors and j < i):
                    continue
                a = close((j,), center=i, launch=starts(i))
                b = close((i,), center=j, launch=starts(j))
                if a and a == b:
                    edges[tuple(sorted((names[i], names[j])))] = a
        panels[launch] = edges
    return [names[i] for i in anchors], [names[i] for i in candidates], panels


def geometry(anchors, candidates, edges, booked, center):
    faces = list(combinations(anchors, 3))
    tetra = list(combinations(anchors, 4))
    panels = {
        kind: census(bases, candidates, edges, booked)
        for kind, bases in (("faces", faces), ("tetrahedra", tetra))
    }
    source = census([b for b in tetra if center not in b], [center], edges, booked)
    panels["tetrahedra_compared_to_source_center"] = source
    volumes = center_tetrahedra(anchors, edges, center)
    witness = None
    distinct = sorted({r["optical_volume"] for r in volumes})
    if len(distinct) > 1:
        v, w = min(zip(distinct, distinct[1:]), key=lambda pair: pair[1] / pair[0])
        witness = [next(r for r in volumes if r["optical_volume"] == x) for x in (v, w)]
    panels.update(
        {
            "reciprocal_ranges": len(edges),
            "center_vertex_positive_tetrahedra": len(volumes),
            "distinct_center_vertex_optical_volumes": len(distinct),
            "closest_distinct_center_vertex_optical_volumes": witness,
        }
    )
    return panels


def center_tetrahedra(anchors, edges, center=None):
    volumes = []
    for base in combinations(anchors, 4):
        if (center is not None and center not in base) or not all(
            tuple(sorted(p)) in edges for p in combinations(base, 2)
        ):
            continue
        vertex = center if center is not None else base[0]
        elsewhere = [x for x in base if x != vertex]
        radial = [edges[tuple(sorted((vertex, x)))] / 2 for x in elsewhere]
        sides = [edges[tuple(sorted(p))] / 2 for p in combinations(elsewhere, 2)]
        result = shape(radial, sides)
        if result is not None:
            volumes.append({"stations": list(base), **result})
    return volumes


def inhibit(peers, index, gate):
    changed = peers.copy()
    for owner, peer in (gate, gate[::-1]):
        slots = np.flatnonzero(changed[index[owner]] == index[peer])
        if len(slots) != 1:
            raise ValueError(
                "The gate control must withhold one reciprocally enrolled link"
            )
        changed[index[owner], slots[0]] = -1
    return changed


def compare_gate(center, original, changed):
    anchors, _, ranges = original
    changed_anchors, _, other = changed
    result = {}
    for launch, earlier in ranges.items():
        later = other[launch]
        common = earlier.keys() & later.keys()
        changed_ranges = [
            {
                "stations": list(k),
                "archived_half_return": earlier[k] / 2,
                "withheld_half_return": later[k] / 2,
            }
            for k in sorted(common)
            if earlier[k] != later[k]
        ]
        base = sorted(set(anchors) & set(changed_anchors))
        fitted = [
            {tuple(v["stations"]): v for v in center_tetrahedra(base, e, center)}
            for e in (earlier, later)
        ]
        both = sorted(fitted[0].keys() & fitted[1].keys())
        differences = [
            k
            for k in both
            if fitted[0][k]["optical_volume"] != fitted[1][k]["optical_volume"]
        ]
        witness = None
        if differences:
            key = min(
                differences,
                key=lambda k: abs(
                    np.log(
                        fitted[1][k]["optical_volume"] / fitted[0][k]["optical_volume"]
                    )
                ),
            )
            witness = {"enrolled": fitted[0][key], "withheld": fitted[1][key]}
        result[launch] = {
            "archived_only_ranges": len(earlier.keys() - later.keys()),
            "withheld_only_ranges": len(later.keys() - earlier.keys()),
            "shared_ranges": len(common),
            "changed_shared_ranges": len(changed_ranges),
            "changed_shared_range_examples": changed_ranges[:4],
            "same_vertices_fit_at_both_gate_settings": len(both),
            "same_vertices_changed_optical_volume": len(differences),
            "smallest_fractional_nonzero_volume_change": witness,
        }
        all_tetra = [
            {tuple(v["stations"]): v for v in center_tetrahedra(base, e)}
            for e in (earlier, later)
        ]
        all_shared = sorted(all_tetra[0].keys() & all_tetra[1].keys())
        different = [
            k
            for k in all_shared
            if all_tetra[0][k]["optical_volume"] != all_tetra[1][k]["optical_volume"]
        ]
        result[launch].update(
            {
                "anywhere_same_vertices_fit": len(all_shared),
                "anywhere_same_vertices_changed_volume": len(different),
                "anywhere_same_vertices_changed_area": sum(
                    all_tetra[0][k]["optical_area"] != all_tetra[1][k]["optical_area"]
                    for k in all_shared
                ),
                "anywhere_changed_examples": [
                    [all_tetra[0][k], all_tetra[1][k]] for k in different[:2]
                ],
            }
        )
    return result


def run(folder, center, source_sites, gates):
    manifest = folder / "manifest.json"
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20 * 4**13:
        raise ValueError("Level 13 native material identity failed")
    verify_file(manifest, identity["archived_manifest_sha256"])
    entry = json.loads(manifest.read_text())["shards"][0]
    graph, rows = read_shard(folder / Path(entry["path"]).name, entry)
    ids, index, peers = patch(graph, rows, center, HALO)
    if len(set(source_sites)) != 4 or any(owner not in index for owner in source_sites):
        raise ValueError("Expected four distinct source owners in the certified halo")
    source_links = []
    for left, right in (source_sites[:2], source_sites[2:]):
        slots = np.flatnonzero(graph[left] == right)
        if len(slots) != 1:
            raise ValueError("The two proposed source endpoints do not share a seam")
        slot = int(slots[0])
        source_links.append(
            {
                "endpoints": [left, right],
                "left_slot": slot,
                "reciprocal_enrollment": peers[index[left], slot] == index[right],
            }
        )
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe = work / "scheduled"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", RUNS / "scheduled.cpp", "-o", exe], check=True
        )
        native = prefix(work, exe, peers, rows[ids, 0])
        anchors, candidates, ranges = arm_ranges(peers, ids, native, center)
        # Rebuild with one additional ring; compare every bounded range including absence.
        outer, outer_index, outer_peers = patch(graph, rows, center, HALO + 1)
        extra = prefix(work, exe, outer_peers, rows[outer, 0])
        if arm_ranges(outer_peers, outer, extra, center) != (
            anchors,
            candidates,
            ranges,
        ):
            raise ValueError("Changing the halo changed a finite measured range")
        treatments = {}
        gate_panels = {}
        for label, gate in gates.items():
            blocked_peers = inhibit(peers, index, gate)
            blocked_native = prefix(work, exe, blocked_peers, rows[ids, 0])
            blocked = arm_ranges(blocked_peers, ids, blocked_native, center)
            control_peers = inhibit(outer_peers, outer_index, gate)
            control = prefix(work, exe, control_peers, rows[outer, 0])
            if arm_ranges(control_peers, outer, control, center) != blocked:
                raise ValueError("The gate comparison failed its enlarged-halo control")
            treatments[label] = (blocked_peers, blocked_native)
            gate_panels[label] = compare_gate(
                center, (anchors, candidates, ranges), blocked
            )
        if any(s not in index for s in source_sites):
            raise ValueError("Source outside verified domain")
        # Independently replay the published transport channel on the four prepared
        # value words. Material response and equilibrium hands must be acquired separately.
        law_inputs = []
        for first, second in ((0, 0), (0, 1), (1, 0), (1, 1)):
            loads = rows[ids, 0].copy()
            values = (2 * first, 2 - 2 * first, 2 * second, 2 - 2 * second)
            for owner, value in zip(source_sites, values, strict=True):
                loads[index[owner]] = value
            arm = prefix(work, exe, peers, loads)
            if not np.array_equal(native & 0xFFF3, arm & 0xFFF3):
                raise ValueError("Source switch changed the finite clock appointment")
            treatment_arrivals = {}
            for label, (blocked_peers, blocked_native) in treatments.items():
                withheld = prefix(work, exe, blocked_peers, loads)
                if not np.array_equal(blocked_native & 0xFFF3, withheld & 0xFFF3):
                    raise ValueError(
                        "Source switch changed withheld-gate range appointment"
                    )
                new_firsts = withheld[index[center], [index[s] for s in source_sites]]
                if any(
                    w != 65535 and ((int(w) >> 2) & 3) != v
                    for w, v in zip(new_firsts, values, strict=True)
                ):
                    raise ValueError("Withheld gate delivered a false source report")
                treatment_arrivals[label] = [
                    None if w == 65535 else int(w) >> 4 for w in new_firsts
                ]
            firsts = arm[index[center], [index[s] for s in source_sites]]
            if (firsts == 65535).any() or tuple((firsts >> 2) & 3) != values:
                raise ValueError("Receiver failed to corroborate source word")
            law_inputs.append(
                {
                    "source_loads": list(values),
                    "center_arrival_versions": (firsts >> 4).tolist(),
                    "withheld_gate_arrival_versions": treatment_arrivals,
                }
            )
    booked = set(o for o in candidates if rows[o, 22] == 1)
    hands = []
    for owner in sorted(booked):
        r = rows[owner]
        peer = int(graph[owner, int(r[23])])
        (back,) = np.flatnonzero(graph[peer] == owner)
        if r[2] == 1:
            linked = 8 | (int(r[31]) << 1) | int(r[32])
        else:
            linked = 16 | ((int(r[35]) & 1) << 1) | (int(r[36]) & 1)
        if rows[peer, 37 + back] != linked:
            raise ValueError("Remote terminal code receipt differs")
        hands.append(
            {
                "owner": owner,
                "enrolled_receiver": peer,
                "remote_code_receipt": linked,
                "outbound_commanded_exposure": int.from_bytes(r[40:42], "little"),
                "return_commanded_exposure": int.from_bytes(r[42:44], "little"),
                "four_local_hand_click_bits": int(r[33]),
            }
        )
    material_receipt = (
        HERE.parents[1] / "thermal_probes/material/level13-source.json"
    )
    material = json.loads(material_receipt.read_bytes())
    if (
        material["center"] != center
        or material["source_sites"] != source_sites
        or set(material["survey_hands"]) != booked
    ):
        raise ValueError(
            "The independent material replay used a different range survey"
        )
    controls = {"quiet_withheld": gates["quiet"], "strict_withheld": gates["active"]}
    if any(material["gate_controls"].get(k) != [v] for k, v in controls.items()):
        raise ValueError("The independent material replay used different controls")
    checks = 0
    matched = {}
    for word, arm in material["survey_hand_readouts"].items():
        matched[word] = {k: arm[k] for k in ("unchanged", *controls)}
        for setting in matched[word].values():
            for h in hands:
                record = setting[str(h["owner"])]
                if (
                    not record["retained"]
                    or record["quadrature_word"] != h["four_local_hand_click_bits"]
                    or record["exposures"]
                    != [
                        h["outbound_commanded_exposure"],
                        h["return_commanded_exposure"],
                    ]
                ):
                    raise ValueError(
                        "Station failed to retain its archived terminal hand"
                    )
                checks += 1
    if checks != len(hands) * 12:
        raise ValueError("Incomplete twelve-arm material check")
    return {
        "level": 13,
        "law": "Reciprocal Seam v3",
        "archive_seed": identity["seed"],
        "source_reader": center,
        "switched_source_sites": source_sites,
        "withheld_gates": gates,
        "withheld_gate_same_station_range_comparison": gate_panels,
        "source_link_bookings": [
            dict(r, reciprocal_enrollment=bool(r["reciprocal_enrollment"]))
            for r in source_links
        ],
        "journal_source_words": law_inputs,
        "manifest_sha256": identity["archived_manifest_sha256"],
        "shard_sha256": entry["sha256"],
        "scheduled_kernel_sha256": digest((RUNS / "scheduled.cpp").read_bytes()),
        "candidate_distance_cap": CANDIDATE_RADIUS,
        "journal_version_cap": LIMIT,
        "halo_radius": HALO,
        "halo_stations": len(ids),
        "control_radius": HALO + 1,
        "control_stations": len(outer),
        "anchors": anchors,
        "candidate_stations": candidates,
        "archived_booked_hands_on_candidates": sorted(booked),
        "native_terminal_hand_readings": hands,
        "four_word_three_gate_hand_comparisons": checks,
        "matched_material_hand_panels_sha256": digest(
            json.dumps(matched, sort_keys=True).encode()
        ),
        "range_panels": {
            lu: geometry(anchors, candidates, e, booked, center)
            for lu, e in ranges.items()
        },
        "protocol": "Replayed the native journal with mutually attested enrollment and two explicit withheld-link controls. A finite tag reader forwards only across corroborated prior-version accesses. Optical ranges are reciprocal half-returns; Euclidean tetrahedron areas and volumes are fits in version units. The independent material replay checks all twelve arms' retained terminal hands, exposures and quadratures.",
        "proper_volume_treatments_measured": 0,
        "independent_interior_clock_transports": 0,
        "proper_area_at_fixed_proper_volume": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--center", type=int)
    cli.add_argument("--sources", type=int, nargs=4)
    cli.add_argument("--gate", type=int, nargs=2)
    cli.add_argument("--active-gate", type=int, nargs=2)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if args.verify:
        deposit = json.loads(OUTPUT.read_text())
        c, s, g = (
            deposit["source_reader"],
            deposit["switched_source_sites"],
            deposit["withheld_gates"],
        )
    else:
        if (
            args.center is None
            or not args.sources
            or not args.gate
            or not args.active_gate
        ):
            cli.error(
                "Supply a source reader with --center and the two oriented seams with --sources"
            )
        c, s, g = (
            args.center,
            args.sources,
            {"quiet": args.gate, "active": args.active_gate},
        )
    out = run(args.cache, c, s, g)
    if args.verify:
        if json.loads(json.dumps(out)) != deposit:
            raise ValueError("Level 13 optical or hand record differs")
        print(
            "Verified bounded four-word Level 13 journal and range survey on both halos."
        )
    else:
        print(json.dumps(out, indent=2))
