"""Forecast a far sharp report from a nearer one on the same recorded route."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...openwave.row_28.clocked_waist_ambiguity import STOP, inventory, relay
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from .elevation_array import first_reports


HERE = Path(__file__).resolve().parent


def read_path(receiver, origin, reports, enrolled):
    """Follow the chosen supplier of the named report, including both endpoints."""
    path = [receiver]
    while receiver != origin:
        version, slot, load = reports[receiver][origin]
        receiver = enrolled(receiver)[slot]
        previous, _, copied_load = reports[receiver][origin]
        require(previous == version - 1 and copied_load == load, "Named supplier did not furnish preceding reading")
        path.append(receiver)
    return path


def measure(material):
    folder = RUNS / "level202-r3000"
    release = json.loads((folder / "level202-central.json").read_text())
    home = int(release["observer_native_address"]) - int(release["key_offset_base"])
    archive = central_reads(folder / release["journal"], release, max_version=STOP)
    lookup = level202_rows(material, release)

    def row(owner):
        return lookup(np.uint64(owner))

    enrolled = enrolled_graph(row)
    # All 90 sources lie beyond both arrays and can reach every reader by version 16.
    origins = sorted((s for s, (v, _, _) in archive.items() if 7 <= v <= 10),
                     key=lambda s: (archive[s][0], s))
    readers = sorted((r for r, (v, _, _) in archive.items() if v <= 6),
                     key=lambda r: (archive[r][0], r))
    local = [r for r in readers if archive[r][0] <= 1]
    calibration = [r for r in readers if archive[r][0] <= 3]
    held = [r for r in readers if archive[r][0] >= 4]
    require(STOP + 10 < release["first_halo_version"], "Named preparations approach the slice boundary")
    reports = first_reports(origins, enrolled, row)
    require(all(reports[home][s] == archive[s] for s in origins), "Central named receipts differ")
    require(all(reports[r][s][2] == archive[s][2] for r in readers for s in origins),
            "Receivers disagree on a source value")
    paths = {(r, s): read_path(r, s, reports, enrolled) for r in [home, *held] for s in origins}
    rows = [[r, [reports[r][s] for s in origins]] for r in readers]
    digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
    panels = {
        name: {"source_pairs": 0, "withheld_receipts": 0, "exact_shift_predictions": 0}
        for name in ("same_central_ingress_and_load", "also_same_shape_at_four_readers",
                     "also_same_shape_at_fifteen_readers", "also_near_on_far_report_central_route")
    }
    tested = []
    residuals = Counter()
    ablation = paths_via_near = perfect = perfect_with_ingresses = 0
    witnesses = {}
    for near, far in combinations(origins, 2):
        first, port, load = archive[near]
        last, other_port, other_load = archive[far]
        gap = last - first
        if gap <= 0 or port != other_port or load != other_load:
            continue

        def same_shape(reader):
            a, b = reports[reader][near], reports[reader][far]
            return b[0] - a[0] == gap and b[1] == a[1]

        near_on_route = near in paths[home, far]
        matching_local = all(same_shape(r) for r in local)
        matching_inner = all(same_shape(r) for r in calibration)
        eligible = [True, matching_local, matching_inner, matching_inner and near_on_route]
        observed = [reports[r][far][0] - reports[r][near][0] for r in held]
        matches = observed.count(gap)
        for panel, include in zip(panels.values(), eligible, strict=True):
            if include:
                panel["source_pairs"] += 1
                panel["withheld_receipts"] += len(held)
                panel["exact_shift_predictions"] += matches
        if not eligible[-1]:
            continue
        # Independently read the far source at the nearer station. Following
        # it on the actual central path supplies the forecasted radial lag.
        transit = reports[near][far][0]
        require(transit == gap, "Selected near source has a different far-source transit lag")
        pair_residual = [v - transit for v in observed]
        require(max(pair_residual) <= 0, "A held first receipt exceeded the available via-near path")
        residuals.update(pair_residual)
        ablation += observed.count(0)
        paths_via_near += sum(near in paths[r, far] for r in held)
        all_match = matches == len(held)
        perfect += all_match
        perfect_with_ingresses += all(same_shape(r) for r in held)
        tested.append([near, far, first, last, port, load, transit, matches])
        # Illustrations selected from completed results: widest central gap,
        # then smallest source addresses in each outcome class.
        label = "all_held_arrivals_agree" if all_match else "held_arrival_differs"
        key = (-gap, near, far)
        if label not in witnesses or key < witnesses[label][0]:
            idx = min(range(len(held)), key=lambda i: pair_residual[i])
            r = held[idx]
            witnesses[label] = (key, {
                "near_far_offsets": [near, far], "central_versions": [first, last],
                "central_ingress_and_load": [port, load], "measured_source_to_source_lag_versions": transit,
                "central_far_report_suppliers_from_home": paths[home, far],
                "held_exact_predictions": matches, "held_receivers": len(held),
                "one_held_receiver": r, "near_far_receipts_version_ingress_load":
                    [list(reports[r][s]) for s in [near, far]],
                "predicted_far_version": reports[r][near][0] + transit,
                "chosen_far_report_route_at_held_receiver": paths[r, far],
            })

    examples = {label: item[1] for label, item in witnesses.items()}
    for case in examples.values():
        reader = case["one_held_receiver"]
        replay, _, _, _ = relay(reader, inventory(reader, enrolled), row, enrolled, lambda a, b: 0)
        require([list(replay[s]) for s in case["near_far_offsets"]] ==
                case["near_far_receipts_version_ingress_load"], "Independent full held-history replay differs")
    return {
        "schema": "reciprocal-seam-v3.same-route-radial-lag.v1",
        "observer": home, "source_count": len(origins), "source_central_versions": [7, 10],
        "inner_readers_including_home": calibration, "withheld_readers": held,
        "journal_sha256": release["journal_file_sha256"], "array_readings_sha256": digest,
        "panels": panels,
        "within_selected_pairs": {
            "withheld_arrivals_predicted_by_omitting_lag": ablation,
            "withheld_far_report_paths_via_near_source": paths_via_near,
            "pairs_with_exact_shift_at_every_held_receiver": perfect,
            "pairs_with_same_normalized_timing_and_ingress_at_every_held_receiver": perfect_with_ingresses,
            "held_observed_minus_forecast_versions_and_counts": sorted([k, n] for k, n in residuals.items()),
            "source_pairs_and_outcomes_sha256": sha256(json.dumps(tested, separators=(",", ":")).encode()).hexdigest(),
        },
        "examples": examples,
        "scope": "The predictor adds the far report's first reception version at the nearer source to the nearer report's first version at a held receiver. Calibration uses the central route and the version differences and supplying slots on the inner array. All sources start at journal version zero. Held results count pair–receiver comparisons; observations share reports and are not independent trials. The version lag is measured for sharp reports on enrolled seams. A supplied path is traced from authenticated records. A physical sky direction, radius, worldline, emission-time synchronization and independently sampled field phase are absent from this test. An external analyst joins the named receivers' readings; the central archive stores its own receipts.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.material)
    if args.verify:
        require(result == json.loads((HERE / "radial-parallax.json").read_text()), "Radial-lag comparison differs")
    else:
        print(json.dumps(result, indent=2))
