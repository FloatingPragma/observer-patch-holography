"""Compare independent clocked acquisitions, timed relays and source-record information distances."""

import argparse
from collections import Counter
from functools import cache
from fractions import Fraction
from hashlib import sha256
import json
from math import log2
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import stage_sources

from ...coupled.native import BOUNDARY_HASH, TABLE_HASH, build_table
from ...experiments.neutral_current.native_preparation import LEGACY_KERNEL_HASH as KERNEL_HASH
from ...coupled.spin_test.archive import shard_frames
from ...observer_tests.geometry.matched_material_disk import verify_file
from ...thermal_probes.material.level13_source import replay
from .level13_strain_ranging import HALO, LIMIT, RUNS, arm_ranges, patch, prefix

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MATERIAL = ROOT / "thermal_probes/material/level13-source.json"
OUT = HERE / "level13-fixed-source-geometry.json"
WEIGHTS = ((2, 2, 2, 2), (3, 1, 1, 3))


def entropy(outcomes, weights):
    mass = Counter()
    for name, weight in zip(outcomes, weights, strict=True):
        mass[name] += weight
    return -sum(p / sum(weights) * log2(p / sum(weights)) for p in mass.values())


@cache
def information_distance(a, b, weights):
    return round(
        2 * entropy(zip(a, b, strict=True), weights)
        - entropy(a, weights)
        - entropy(b, weights),
        12,
    )


def measured_partitions(names, ix, observations, source):
    """Which of the four preparations can this observer distinguish by its named source reports?"""
    panels = []
    positions = [ix[s] for s in source]
    for version in range(LIMIT + 1):
        partitions = {}
        for o in names:
            words = observations[:, ix[o], positions]
            labels = np.where((words >> 4) <= version, (words >> 2) & 3, 255)
            # Canonical partitions remove constant site identities and local recodings.
            groups = {}
            partitions[o] = tuple(
                groups.setdefault(tuple(w), len(groups)) for w in labels
            )
        panels.append(partitions)
    return panels


def source_information(candidates, ranges, partitions):
    rows = []
    witness = None
    references = {}
    for version, partition in enumerate(partitions):
        partition_sizes = Counter(partition[o] for o in candidates)
        same, changed = 0, 0
        for (a, b), returned in sorted(ranges.items()):
            left, right = partition[a], partition[b]
            x, y = [information_distance(left, right, w) for w in WEIGHTS]
            if x == 0 and y == 0:
                same += 1
            if x != y:
                changed += 1
                if witness is None or (x - y) > witness["decrease_in_bits"]:
                    witness = dict(
                        stations=[a, b],
                        version=version,
                        source_partitions=[left, right],
                        independent_bits=x,
                        correlated_bits=y,
                        decrease_in_bits=round(x - y, 12),
                        measured_reciprocal_half_return=returned / 2,
                    )
            if left == right and len(set(left)) == 4:
                references.setdefault(returned / 2, [version, a, b])
        rows.append(
            dict(
                version=version,
                represented_source_partitions=len(partition_sizes),
                independently_ranged_pairs=len(ranges),
                zero_information_distance_pairs=same,
                source_dependent_information_distance_pairs=changed,
                observers_with_all_four_words_distinct=sum(
                    n for p, n in partition_sizes.items() if len(set(p)) == 4
                ),
            )
        )
    return dict(
        readout="Variation of information in bits across the four controlled source preparations.",
        portfolio_weights_eighths=WEIGHTS,
        appointments=rows,
        largest_decrease=witness,
        different_nonzero_half_returns_with_zero_distance={
            str(k): v for k, v in sorted(references.items())
        },
    )


def clock_panel(work, table, deposits, names, ix, graph, source, candidates):
    native = stage_sources(work)
    verify_file(native / "coupled_run.cpp", KERNEL_HASH)
    verify_file(native / "boundary_closure.hpp", BOUNDARY_HASH)
    verify_file(table, TABLE_HASH)
    exe = work / "fixed"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O2",
            "-I",
            native,
            HERE / "fixed_source_clocks.cpp",
            "-o",
            exe,
        ],
        check=True,
    )
    reverse = np.full((len(names), 3), 255, dtype="u1")
    links = np.full((len(names), 3), 2**32 - 1, dtype="<u4")
    for i, o in enumerate(names):
        for slot, p in enumerate(graph[o]):
            peer = int(p)
            if peer in ix:
                links[i, slot] = ix[peer]
                reverse[i, slot] = list(graph[peer]).index(o)
    # A terminal's material eligibility depends on its own stock/birth and
    # its receiver's. The ballot winner is fixed before any stock is inspected.
    material_changed = set()

    def reading(owner):
        return tuple(map(int, graph[owner])), deposits["receipt"][owner]

    for word, loads in source["arm_inputs"].items():
        arm = replay(reading, dict(zip(source["source_sites"], loads, strict=True)))
        if (
            arm["changed_contacts"] != source["arms"][word]["changed_contacts"]
            or {str(k): v for k, v in arm["terminal_changes"].items()}
            != source["arms"][word]["terminal_changes"]
        ):
            raise ValueError("Native sharp source closure changed")
        material_changed.update(map(int, arm["terminal_changes"]))
        for event in arm["changed_contacts"]:
            if event["arm"][2] != event["baseline"][2]:
                material_changed.update(event["sites"])
    affected_families = {o // 4 for o in material_changed}
    possible_clock_change = sorted(
        4 * f + s for f in affected_families for s in range(4)
    )
    report = sorted(set(candidates) | set(possible_clock_change))
    core = np.zeros(len(names), dtype="u1")
    index = [ix[o] for o in report]
    core[index] = 1
    for name, array in (
        ("keys", np.asarray(names, dtype="<u8")),
        ("peers", links),
        ("reverse", reverse),
        ("ports", deposits["mouths"][names, :3]),
        ("core", core),
    ):
        array.tofile(work / name)
    outcomes = {}
    for word, loads in sorted(source["arm_inputs"].items()):
        prepare = np.full(len(names), 255, dtype="u1")
        prepare[[ix[o] for o in source["source_sites"]]] = loads
        prepare.tofile(work / "loads")
        subprocess.run(
            [exe, work, table, str(len(names)), str(source["seed"])], check=True
        )
        path = work / "readings"
        readings = np.fromfile(path, dtype="u1").reshape(-1, 48)[index]
        path.unlink()
        if not np.all(readings[:, 47] == 1):
            raise ValueError("Core readings depend on omitted owners")
        outcomes[word] = readings
    ordinary = outcomes["11"]
    if not np.array_equal(ordinary, deposits["receipt"][report]):
        raise ValueError("Native baseline differs from the complete Level 13 archive")
    status = {}
    detector_changes = []
    acquired_changed = []
    pointer_changes = []
    acquired_in_every_arm = []
    for j, o in enumerate(report):
        ids = [p[j, 22] for p in outcomes.values()]
        if len(set(ids)) > 1:
            status[str(o)] = list(map(int, ids))
        if len({k == 1 for k in ids}) > 1:
            acquired_changed.append(o)
        if all(k == 1 for k in ids):
            acquired_in_every_arm.append(o)
        cols = [24, 25, 26, 27, 28, 29, 33, 40, 41, 42, 43]
        if any(
            not np.array_equal(p[j, cols], ordinary[j, cols]) for p in outcomes.values()
        ):
            detector_changes.append(o)
        recorded_material = [31, 32, 34, 35, 36, 37, 38, 39, 45, 46]
        if any(
            not np.array_equal(p[j, recorded_material], ordinary[j, recorded_material])
            for p in outcomes.values()
        ):
            pointer_changes.append(
                {
                    "station": o,
                    "fields": [
                        k
                        for k in recorded_material
                        if len({int(p[j, k]) for p in outcomes.values()}) > 1
                    ],
                }
            )
    return dict(
        owners=len(report),
        certified_source_sensitive_terminal_owner_superset=possible_clock_change,
        reported_owners=report,
        acquired_in_all_words=acquired_in_every_arm,
        changed_terminal_status_00_01_10_11=status,
        changed_terminal_acquisitions=acquired_changed,
        changed_clock_or_chart_records=detector_changes,
        changed_terminal_material_fields=pointer_changes,
        complete_native_core_readings_sha256={
            k: sha256(v.tobytes()).hexdigest() for k, v in outcomes.items()
        },
    )


def conformal_witness(stations):
    """Exact moments for a C² unit-ball bump (1-r²)^3, cut off at radius 1."""
    coefficients = (1, -3, 3, -1)
    disk = 2 * sum(Fraction(c, 2 * k + 2) for k, c in enumerate(coefficients))
    ball = 4 * sum(Fraction(c, 2 * k + 3) for k, c in enumerate(coefficients))
    normalization = Fraction(1, 2)
    volume_slope = ball / 2 - normalization * ball
    area_slope = Fraction(2, 3) * disk
    if (volume_slope, area_slope) != (0, Fraction(1, 6)):
        raise ValueError("Conformal bump moments failed")
    return dict(
        stationary_observers=stations,
        disjoint_support_candidates_per_location=stations + 1,
        ball_volume_moment_in_pi_radius_cubed=str(ball),
        compensating_interior_weight=str(normalization),
        exact_volume_change_in_pi_radius_cubed=str(volume_slope),
        boundary_area_slope_in_pi_radius_squared=str(area_slope),
        assumptions="Optical null paths and finite stationary clocks in one static metric completion. "
        "Euclidean tetrahedron for the displayed coefficients. Optical paths remain conformally invariant. "
        "Proper geometry outside clock locations is independently adjustable in this class.",
    )


def run(directory, table):
    source = json.loads(MATERIAL.read_text())
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    manifest = directory / "manifest.json"
    verify_file(manifest, identity["archived_manifest_sha256"])
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20 * 4**13:
        raise ValueError("Level 13 material identity failed")
    entry = json.loads(manifest.read_text())["shards"][0]
    deposits = np.concatenate(
        list(shard_frames((directory / Path(entry["path"]).name).read_bytes(), entry))
    )
    if not np.array_equal(deposits["keys"][:, 0], np.arange(len(deposits))):
        raise ValueError("Missing archive owner")
    graph, rows = deposits["keys"][:, 1:], deposits["receipt"]
    center = source["center"]
    names, ix, links = patch(graph, rows, center, HALO)
    with TemporaryDirectory() as directory:
        work = Path(directory)
        exe = work / "scheduled"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", RUNS / "scheduled.cpp", "-o", exe], check=True
        )
        journals = []
        for word, loads in sorted(source["arm_inputs"].items()):
            values = rows[names, 0].copy()
            values[[ix[o] for o in source["source_sites"]]] = loads
            journals.append(prefix(work, exe, links, values))
        observations = np.stack(journals)
        unfitted = arm_ranges(links, names, journals[0], center)
        anchors, candidates, ranges = unfitted
        if not all(np.array_equal(j & 0xFFF3, journals[0] & 0xFFF3) for j in journals):
            raise ValueError("Observed source word changed a relay instruction")
        parties = measured_partitions(
            candidates, ix, observations, source["source_sites"]
        )
        information = source_information(candidates, ranges["version_zero"], parties)
        # Primary Book conflict footprints can extend farther than the timed tag survey.
        clock_radius = 70
        reached = {center}
        front = {center}
        for _ in range(clock_radius):
            front = {
                int(peer)
                for owner in front
                for peer in graph[owner]
                if int(peer) < len(graph)
            } - reached
            reached.update(front)
        clock_names = sorted(reached)
        clocks = clock_panel(
            work,
            table or build_table(work),
            deposits,
            clock_names,
            {o: i for i, o in enumerate(clock_names)},
            graph,
            source,
            candidates,
        )
        clocks["primary_halo_radius"] = clock_radius
        clocks["primary_halo_owners"] = len(clock_names)
    return dict(
        level=13,
        source_reader=center,
        source_sites=source["source_sites"],
        source_words=source["arm_inputs"],
        shard_sha256=entry["sha256"],
        sphere_material_manifest_sha256=identity["archived_manifest_sha256"],
        native_acquisition_kernel_sha256=KERNEL_HASH,
        response_table_sha256=TABLE_HASH,
        halo=HALO,
        halo_owners=len(names),
        range_anchors=len(anchors),
        range_receivers=len(candidates),
        terminal_acquisitions=clocks,
        source_information=information,
        fixed_volume_area_ambiguity=conformal_witness(clocks["owners"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.cache, args.table)
    if args.verify:
        if json.loads(json.dumps(result)) != json.loads(OUT.read_text()):
            raise ValueError("Fixed-source geometry receipt differs")
        print(
            "Verified Level 13 native terminal acquisitions and source-information distances."
        )
    else:
        print(json.dumps(result, indent=2))
