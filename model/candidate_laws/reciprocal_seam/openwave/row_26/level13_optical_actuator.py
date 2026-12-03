"""Search nearby enrolled gates for a change of the same four-marker optical fit."""

import argparse
from functools import cache
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from .level13_strain_ranging import (
    HERE,
    HALO,
    LIMIT,
    RUNS,
    arm_ranges,
    center_tetrahedra,
    inhibit,
    patch,
    prefix,
)
from ...observer_tests.geometry.matched_material_disk import read_shard, verify_file
from .level2_interior_clock import census

OUT = HERE / "level13-optical-actuator.json"
MATERIAL = HERE.parents[1] / "thermal_probes/material/level13-source.json"


def edges_at_zero(peers, names, words, anchors):
    """Use only newly supplied origins, in slot order, at each productive local version."""
    supply = []
    for step in range(1, LIMIT + 1):
        mask = (words >> 4) == step
        supply.append(
            np.stack(
                [np.any(mask & ((words & 3) == slot), axis=1) for slot in range(3)],
                axis=1,
            )
        )
    registry = {o: i for i, o in enumerate(names)}

    @cache
    def launch(owner, version):
        previous = np.zeros(len(names), dtype=bool)
        previous[registry[owner]] = True
        earliest = np.full(len(names), LIMIT + 1, dtype=int)
        earliest[registry[owner]] = version
        for t in range(version, LIMIT):
            mask = supply[t]
            following = (mask.any(axis=1) & previous) | (mask & previous[peers]).any(
                axis=1
            )
            earliest[following & (earliest > t + 1)] = t + 1
            previous = following
        return earliest

    def duration(left, right):
        at = launch(left, 0)[registry[right]]
        if at > LIMIT:
            return None
        back = launch(right, int(at))[registry[left]]
        return int(back) if back <= LIMIT else None

    edges = {}
    for a, b in combinations(sorted(anchors), 2):
        f = duration(a, b)
        if f and f == duration(b, a):
            edges[a, b] = f
    return edges


def run(folder):
    material = json.loads(MATERIAL.read_text())
    geometry = json.loads((HERE / "level13-strain-ranging.json").read_text())
    center = material["center"]
    source = material["source_sites"]
    if (
        center != geometry["source_reader"]
        or source != geometry["switched_source_sites"]
    ):
        raise ValueError("Pressure and range sources differ")
    manifest = folder / "manifest.json"
    verify_file(manifest, geometry["manifest_sha256"])
    entry = json.loads(manifest.read_bytes())["shards"][0]
    graph, rows = read_shard(folder / Path(entry["path"]).name, entry)
    ids, ix, peers = patch(graph, rows, center, HALO)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe = work / "scheduled"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", RUNS / "scheduled.cpp", "-o", exe], check=True
        )
        native = prefix(work, exe, peers, rows[ids, 0])
        depth = native[ix[center]] >> 4
        radius = max(int(depth[ix[s]]) for s in source)
        inside = set(o for o in ids if depth[ix[o]] <= radius)
        reserved = {
            tuple(sorted(source[:2])),
            tuple(sorted(source[2:])),
            tuple(sorted(material["meter_sites"])),
        }
        candidates = {
            "outward_at_first_source_coverage": set(),
            "internal_quiet": set(),
        }
        for owner in sorted(inside):
            for slot, p in enumerate(peers[ix[owner]]):
                if p < 0:
                    continue
                peer = ids[int(p)]
                pair = tuple(sorted((owner, peer)))
                if pair in reserved:
                    continue
                if peer not in inside:
                    candidates["outward_at_first_source_coverage"].add(pair)
                elif (int(rows[owner, 4 + slot]) >> 4) == 0:
                    candidates["internal_quiet"].add(pair)
        anchors = sorted(geometry["anchors"])
        reference = edges_at_zero(peers, ids, native, anchors)
        corroborated = arm_ranges(peers, ids, native, center)[2]["version_zero"]
        if reference != {
            k: v for k, v in corroborated.items() if all(i in anchors for i in k)
        }:
            raise ValueError(
                "Vectorized reader differs from the independently checked tag instrument"
            )
        fits = {tuple(r["stations"]): r for r in center_tetrahedra(anchors, reference)}
        results = []
        first_choice = None
        ranking = []
        booked = set(geometry["archived_booked_hands_on_candidates"])
        for family, gates in candidates.items():
            for gate in sorted(gates):
                omitted = inhibit(peers, ix, list(gate))
                altered = prefix(work, exe, omitted, rows[ids, 0])
                actual = [int(altered[ix[center], ix[s]]) >> 4 for s in source]
                if any(t > LIMIT for t in actual):
                    results.append(
                        {"kind": family, "gate": list(gate), "received_source": False}
                    )
                    continue
                edges = edges_at_zero(omitted, ids, altered, anchors)
                common_anchors = [
                    o for o in anchors if int(altered[ix[o], ix[center]]) >> 4 <= 3
                ]
                new = {
                    tuple(r["stations"]): r
                    for r in center_tetrahedra(common_anchors, edges)
                }
                shared = sorted(fits.keys() & new.keys())
                changing = [
                    k
                    for k in shared
                    if fits[k]["optical_volume"] != new[k]["optical_volume"]
                ]
                results.append(
                    {
                        "kind": family,
                        "gate": list(gate),
                        "received_source": True,
                        "common_fits": len(shared),
                        "changed_fit_volumes": len(changing),
                    }
                )
                if not changing:
                    continue
                certified = arm_ranges(omitted, ids, altered, center)
                interior = census(
                    changing, certified[1], certified[2]["version_zero"], booked
                )
                results[-1]["changed_fit_interior_comparisons"] = {
                    key: interior[key]
                    for key in (
                        "positive_simplex_bases",
                        "complete_range_assignments",
                        "strict_interior",
                        "interior_with_booked_hand",
                    )
                }
                if first_choice is None:
                    # Prefer a source vertex, then the smallest nonzero fractional deformation.
                    chosen = min(
                        changing,
                        key=lambda k: (
                            center not in k,
                            abs(
                                np.log(
                                    new[k]["optical_volume"] / fits[k]["optical_volume"]
                                )
                            ),
                            k,
                        ),
                    )
                    first_choice = (gate, family, chosen)
                for k in changing:
                    v0, v1 = fits[k]["optical_volume"], new[k]["optical_volume"]
                    difference = abs(v0 - v1)
                    ranking.append((difference, difference / v0, gate, family, k))
                _, _, _, _, local = min(x for x in ranking if x[2] == gate)
                results[-1]["smallest_optical_volume_change"] = {
                    "stations": list(local),
                    "enrolled": fits[local]["optical_volume"],
                    "withheld": new[local]["optical_volume"],
                }

        def certify(gate, family, chosen):
            omitted = inhibit(peers, ix, list(gate))
            altered = prefix(work, exe, omitted, rows[ids, 0])
            edges = edges_at_zero(omitted, ids, altered, anchors)
            certified = arm_ranges(omitted, ids, altered, center)
            held_markers = {i for i in chosen if rows[i, 22] == 1}
            if any(
                certified[2]["version_zero"][e] != edges[e]
                for e in combinations(chosen, 2)
            ):
                raise ValueError(
                    "Chosen optical changes lack matching sender and receiver records"
                )
            larger, lix, lpeers = patch(graph, rows, center, HALO + 1)
            lp = inhibit(lpeers, lix, list(gate))
            extra = prefix(work, exe, lp, rows[larger, 0])
            verified = arm_ranges(lp, larger, extra, center)
            if verified != certified:
                raise ValueError("Altered fit failed the independent larger-halo test")
            arm_observations = []
            for a, b in product((0, 1), repeat=2):
                loads = rows[ids, 0].copy()
                vals = (2 * a, 2 - 2 * a, 2 * b, 2 - 2 * b)
                for o, q in zip(source, vals, strict=True):
                    loads[ix[o]] = q
                arm = prefix(work, exe, omitted, loads)
                seen = arm[ix[center], [ix[s] for s in source]]
                if (
                    not np.array_equal(arm & 0xFFF3, altered & 0xFFF3)
                    or tuple((seen >> 2) & 3) != vals
                ):
                    raise ValueError("Four-word matched measurement failed")
                arm_observations.append(
                    {
                        "loads": list(vals),
                        "received_at_versions": (seen >> 4).tolist(),
                    }
                )
            interior = {}
            for label, ranges, visible in (
                ("enrolled", corroborated, geometry["candidate_stations"]),
                ("withheld", certified[2]["version_zero"], certified[1]),
            ):
                interior[label] = census(
                    [chosen],
                    visible,
                    ranges,
                    set(geometry["archived_booked_hands_on_candidates"]),
                )
            restored = omitted.copy()
            for owner, peer in (gate, gate[::-1]):
                slot = np.flatnonzero(peers[ix[owner]] == ix[peer]).item()
                restored[ix[owner], slot] = ix[peer]
            restored_words = prefix(work, exe, restored, rows[ids, 0])
            if not np.array_equal(restored_words, native):
                raise ValueError(
                    "Restored enrollment failed to reproduce the original journals"
                )
            restored_ranges = arm_ranges(restored, ids, restored_words, center)[2][
                "version_zero"
            ]
            restored_fit = center_tetrahedra(chosen, restored_ranges)
            if restored_fit != [fits[chosen]]:
                raise ValueError(
                    "Restored enrollment did not recover the same optical marker fit"
                )
            return {
                "gate": list(gate),
                "kind": family,
                "marker_stations": list(chosen),
                "enrolled": fits[chosen],
                "withheld": center_tetrahedra(chosen, edges)[0],
                "restored": restored_fit[0],
                "enrolled_half_returns": [
                    reference[e] / 2 for e in combinations(chosen, 2)
                ],
                "withheld_half_returns": [
                    edges[e] / 2 for e in combinations(chosen, 2)
                ],
                "restored_half_returns": [
                    restored_ranges[e] / 2 for e in combinations(chosen, 2)
                ],
                "archived_marker_hands": sorted(held_markers),
                "interior_comparisons": interior,
                "source_observations": arm_observations,
            }

        positive = certify(*first_choice) if first_choice else None
        fine = relative = None
        if ranking:
            delta, fraction, gate, family, chosen = min(ranking)
            fine = certify(gate, family, chosen)
            fine["absolute_volume_change"] = delta
            fine["fractional_volume_change"] = fraction
            delta, fraction, gate, family, chosen = min(
                ranking, key=lambda x: (x[1], x[0], x[2], x[4])
            )
            relative = {
                "gate": list(gate),
                "kind": family,
                "stations": list(chosen),
                "absolute_volume_change": delta,
                "fractional_volume_change": fraction,
            }
    return {
        "level": 13,
        "source_reader": center,
        "source_sites": source,
        "source_complete_radius": radius,
        "source_region_station_count": len(inside),
        "control_domain": list(candidates),
        "available_gates_by_class": {k: len(v) for k, v in candidates.items()},
        "gates_evaluated": len(results),
        "gate_trials": results,
        "positive_control": positive,
        "fine_control": fine,
        "smallest_fractional_volume_change": relative,
        "survey": "Version-zero reciprocal tag launches through appointment 12. Marker sets require a positive six-range Euclidean fit with identical station identities in both conditions.",
        "interpretation": "A gate changes routing. A changed optical fit demonstrates sensitivity of the comparison to routing. A proper regional strain measurement would require independent calibration of interior volume, local proper time and boundary work.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.cache)
    if args.verify:
        if json.loads(json.dumps(result)) != json.loads(OUT.read_bytes()):
            raise ValueError("Gate scan changed")
        print("Verified the Level 13 optical actuator search.")
    else:
        print(json.dumps(result, indent=2))
