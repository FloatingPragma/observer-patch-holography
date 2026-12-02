"""Compare held target arrival versions at the resolution of the native journal."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows
from .elevation_array import first_reports


HERE = Path(__file__).resolve().parent
ORDER = HERE.parent / "observer_tests" / "causality"


def flight_times(readings, positions, home, target, references, depth):
    # The target contributes neither a source nor a receiver to this calibration.
    # Set the reference emission offset at home to zero to remove the arbitrary epoch.
    receivers = sorted(set(positions) - {target})
    receiver_offsets = {s: i for i, s in enumerate(receivers)}
    training = []
    responses = []
    for source_id, source in enumerate([home, *references]):
        for receiver in receivers:
            line = np.zeros(2 + len(receivers) + 1)
            if source_id:
                line[source_id - 1] = 1
            line[2 + receiver_offsets[receiver]] = 1
            line[-1] = np.linalg.norm(positions[source] - positions[receiver])
            training.append(line)
            responses.append(readings[receiver][source][0])
    design = np.asarray(training)
    fit, _, rank, _ = np.linalg.lstsq(design, responses, rcond=None)
    if rank != design.shape[1] or fit[-1] <= 0:
        raise ValueError("Fixed-landmark timing calibration lacks an identifiable positive scale")
    training_error = np.max(np.abs(design @ fit - responses))
    target_location = positions[target].copy()
    target_location[2] = depth
    # Refer every prediction to the target's single released central arrival.
    # This removes the unknown target emission epoch under either hypothesis.
    reference_distance = np.linalg.norm(target_location - positions[home])
    central_time = readings[home][target][0]
    predictions = []
    for receiver in receivers:
        if receiver == home:
            continue
        distance = np.linalg.norm(target_location - positions[receiver])
        offset = fit[2 + receiver_offsets[receiver]] - fit[2 + receiver_offsets[home]]
        expected = central_time + offset + fit[-1] * (distance - reference_distance)
        observed = readings[receiver][target][0]
        predictions.append({"receiver": receiver, "predicted_versions": round(float(expected), 8),
                            "recorded_version": observed})
    errors = [abs(p["predicted_versions"] - p["recorded_version"]) for p in predictions]
    return {
        "depth": depth, "charted_range": float(reference_distance),
        "versions_per_chart_unit": round(float(fit[-1]), 10),
        "fixed_source_training_timestamps": len(responses),
        "largest_calibration_error_versions": round(float(training_error), 8),
        "held_target_timestamps": predictions,
        "largest_held_error_versions": round(max(errors), 8),
        "exact_held_versions_after_rounding": sum(e < 0.5 for e in errors),
    }


def measure(material):
    bearing = json.loads((HERE / "range-bearing.json").read_text())
    geometry = json.loads((ORDER / "order-geometry.json").read_text())
    if geometry["source_order_uncompressed_sha256"] != bearing["native_order_sha256"]:
        raise ValueError("Geometry and bearing instrument belong to different records")
    home = bearing["observer_offset"]
    target, *references = bearing["landmarks_by_native_slot"]
    positions = {
        s: np.array([x, y, 0.0]) for (s, v), (_, x, y) in
        zip(geometry["events_in_coordinate_order"], geometry["flat_two_space_one_time_coordinates_t_x_y"], strict=True)
    }
    folder = RUNS / "level202-r3000"
    manifest = json.loads((folder / "level202-central.json").read_text())
    lookup = level202_rows(material, manifest)

    def row(owner):
        return lookup(np.uint64(owner))

    neighbors = enrolled_graph(row)
    sources = [home, target, *references]
    if [neighbors(home)[slot] for slot in range(3)] != sources[1:]:
        raise ValueError("Wrong landmark identities")
    readings = first_reports(sources, neighbors, row)
    archived = central_reads(folder / manifest["journal"], manifest, max_version=16)
    if any(readings[home][s] != archived[s] for s in sources):
        raise ValueError("Target or reference differs from the archived central first receipt")
    fits = [flight_times(readings, positions, home, target, references, h)
            for h in [0, geometry["nonplanar_order_witness"]["chosen_z_chart_units"]]]
    paired = zip(fits[0]["held_target_timestamps"], fits[1]["held_target_timestamps"], strict=True)
    differences = [abs(x["predicted_versions"] - y["predicted_versions"]) for x, y in paired]
    return {
        "schema": "reciprocal-seam-v3.landmark-elevation-resolution.v1",
        "observer_offset": home, "target_and_two_fixed_offsets": [target, *references],
        "journal_sha256": manifest["journal_file_sha256"],
        "order_sha256": geometry["source_order_uncompressed_sha256"],
        "fits": fits, "largest_difference_between_held_predictions_versions": round(max(differences), 8),
        "scope": "Finite-range Euclidean pulse timing witness on the earlier chart positions. The three fixed emitters calibrate additive emission and receiver offsets and one positive common time per chart unit by least squares. One central target timestamp fixes its unknown emission epoch. The remaining seven target timings are held out. Rounding continuous predictions to whole journal versions is a hypothetical acquisition rule. The native archive has ordinal first receipts and supplies no sub-version field phase, surveyed physical array or proper clock for these sharp reports.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.material)
    if args.verify:
        if result != json.loads((HERE / "elevation-resolution.json").read_text()):
            raise ValueError("Held timing comparison differs from the receipt")
    else:
        print(json.dumps(result, indent=2))
