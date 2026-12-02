"""Measure the directional timing profile of three named Level 202 sources."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...openwave.row_28.clocked_waist_ambiguity import STOP, inventory, relay
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from ..observer_tests.causality.observer_past import checked_preparation


HERE = Path(__file__).resolve().parent


def first_reports(origins, neighbors, row):
    """Follow the four native sharp reports through the versioned union rule."""
    domain = set().union(*(inventory(source, neighbors) for source in origins))
    received = {reader: {} for reader in domain}
    for source in origins:
        received[source][source] = (0, 3, checked_preparation(source, row, neighbors))
    fresh = {reader: tuple(reads) for reader, reads in received.items()}
    for version in range(1, STOP + 1):
        next_fresh = {}
        for reader, records in received.items():
            new = []
            for slot, peer in sorted(neighbors(reader).items()):
                for source in fresh.get(peer, ()):
                    if source not in records:
                        records[source] = (version, slot, received[peer][source][2])
                        new.append(source)
            next_fresh[reader] = new
        fresh = next_fresh
    return received


def measure(material):
    folder = RUNS / "level202-r3000"
    release = json.loads((folder / "level202-central.json").read_text())
    home = int(release["observer_native_address"]) - int(release["key_offset_base"])
    require(2 * STOP + 1 < release["first_halo_version"], "Array approaches the halo")
    central = central_reads(folder / release["journal"], release, max_version=STOP)
    lookup = level202_rows(material, release)

    def row(owner):
        return lookup(np.uint64(owner))

    neighbors = enrolled_graph(row)
    sources = [home, *[neighbors(home)[slot] for slot in range(3)]]
    bearing = json.loads((HERE / "range-bearing.json").read_text())
    require(sources == [bearing["observer_offset"], *bearing["landmarks_by_native_slot"]],
            "Unexpected target or fixed landmarks")
    forward = first_reports(sources, neighbors, row)
    require(all(forward[home][s] == central[s] for s in sources), "Released central receipts differ")
    reverse = {}
    for receiver in sources:
        reverse[receiver], _, _, _ = relay(receiver, inventory(receiver, neighbors), row, neighbors,
                                           lambda source, dest: 0)
    require(reverse[home] == central, "Central full-prefix replay differs")

    first_versions = [[forward[r][s][0] for s in sources] for r in sources]
    require(first_versions == [[0,1,1,1], [1,0,2,2], [1,2,0,2], [1,2,2,0]],
            "Four-station timing calibration differs")
    panels = {"train_2_to_10": [], "held_11_to_15": []}
    for reader, (radius, _, _) in sorted(central.items()):
        if not 2 <= radius < STOP:
            continue
        readings = [forward[reader][source] for source in sources]
        for source, (version, slot, load) in zip(sources, readings, strict=True):
            require(slot < 3 and load == forward[source][source][2]
                    and reverse[source][reader][0] == version, "Unmatched report or reciprocal lag")
        # Subtract the central and receiver's reference-source arrival.
        # This cancels separate additive station and emission offsets at a common rate.
        profile = tuple(readings[k][0] - readings[0][0] -
                        (first_versions[0][k] - first_versions[0][0]) for k in (1, 2, 3))
        part = "train_2_to_10" if radius <= 10 else "held_11_to_15"
        panels[part].append((reader, radius, readings, profile))

    # Find a pair in the held array at even the same central shell with identical
    # fixed-landmark measurements but different target differences.
    witness = next((first, second) for first, second in combinations(panels["held_11_to_15"], 2)
                   if first[1] == second[1] and first[3][1:] == second[3][1:]
                   and first[3][0] != second[3][0])
    for reader, _, readings, _ in witness:
        replay, _, _, _ = relay(reader, inventory(reader, neighbors), row, neighbors, lambda s, d: 0)
        require(readings == [replay[s] for s in sources], "Held full journal differs from the four-report projection")

    panel_counts = {}
    for key, panel in panels.items():
        counts = Counter(profile for _, _, _, profile in panel)
        panel_counts[key] = {"receivers": len(panel), "target_fixed1_fixed2_count":
                             [[*profile, n] for profile, n in sorted(counts.items())]}
    all_rows = [entry for panel in panels.values() for entry in panel]
    digest = sha256(json.dumps(all_rows, separators=(",", ":")).encode()).hexdigest()
    # In a reciprocal prompt ruler the two opposite one-way version lags
    # average to a physical distance, up to one positive speed and clock factor.
    radial = first_versions[0][1]
    require(all(first_versions[i][j] == 2 * radial for i, j in combinations((1, 2, 3), 2)),
            "Different held optical prediction")
    require(all(b not in neighbors(a).values() for a,b in combinations(sources[1:],2)),
            "Named peers have a direct enrolled link")
    return {
        "schema": "reciprocal-seam-v3.target-reception-array.v1", "origins_home_target_fixed1_fixed2": sources,
        "archived_central_prefix_receipts": len(central), "local_version_cut": STOP,
        "journal_sha256": release["journal_file_sha256"],
        "material_sha256": {k: release["inputs_sha256"][k] for k in
                            ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "array_rows_sha256": digest, "differential_profiles": panel_counts,
        "held_same_shell_witness": [{"receiver": r, "central_report_version": v,
                                     "forward_version_ingress_load_by_origin": [list(hit) for hit in reads],
                                     "target_fixed1_fixed2_differentials": list(profile)}
                                    for r, v, reads, profile in witness],
        "calibration": {
            "arrival_matrix_receivers_by_origins": first_versions,
            "ruler_premises": "Fixed stations, reciprocal prompt direct flights, common constant version-to-proper-time rate and speed. A station contributes its own source at version zero; averaging opposite origin-to-receiver lags eliminates arbitrary station clock offsets.",
            "training": "The three home distances equal 1 in common lag units. The fixed-to-fixed distance is 2 and forces opposite directions. The measured target-to-fixed1 distance is also 2, placing the target opposite fixed1 and hence at fixed2.",
            "held_target_to_fixed2_lag_predicted": 0, "held_target_to_fixed2_lag_observed_each_way": 2,
            "equivalent_cosine_gram_eigenvalues": [-1,2,2],
        },
        "ambiguity_with_reciprocal_service_delays": {
            "assumed_chart_time_per_version": 100, "named_radius_upper_bound": 85,
            "alternative_other_station_radius_upper_bound": 1,
            "proof": "Keep the named home and three source locations of either trial chart. Assign the remaining receivers distinct positions in a radius-one ball around home. No two of the three named sources share a direct enrolled link. Every used link therefore has length at most 86. With chart speed one, a reciprocal wait of 100 minus this link length gives every report the same one-version leg duration. The native schedule and slot tie-break are identical for the two elevations on the entire array. This exhibits ambiguity under unknown link delays for sharp arrivals; it asserts no metric/causal-order equivalence for the complete observer histories.",
        },
        "scope": "Native original preparation loads, ingress and first-arrival versions. The central original prefix is checked against the release, and forward observations elsewhere are replays. The panels are disjoint groups of receivers selected by the central arrival version of their own reports. A target contrast in this array means source-specific directional routing; a Euclidean sky bearing or a calibrated material-field wavefront would require a further independently verified measurement.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.material)
    if args.verify:
        require(result == json.loads((HERE / "elevation-array.json").read_text()), "Array result changed")
    else:
        print(json.dumps(result, indent=2))
