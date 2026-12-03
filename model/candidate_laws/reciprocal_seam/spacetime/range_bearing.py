"""Test the two Level 202 placements against the central native port angles."""

import argparse
from itertools import combinations
import json
from math import acos, asin, degrees, sqrt
from pathlib import Path

import numpy as np

from .rank_attachment import slow_gram


HERE = Path(__file__).resolve().parent
CAUSALITY = HERE.parent / "observer_tests" / "causality"


def angular_readouts(gram):
    """Rays are indexed target, fixed landmark, fixed landmark."""
    angles = [degrees(acos(float(gram[i, j]))) for i, j in combinations(range(3), 2)]
    # Normalized triple product gives elevation without choosing an orientation.
    elevation = sqrt(max(0.0, float(np.linalg.det(gram)))) / sqrt(1 - gram[1, 2] ** 2)
    return {
        "angle_degrees_target_fixed1_target_fixed2_fixed1_fixed2": np.round(angles, 8).tolist(),
        "target_absolute_normal_component": round(float(elevation), 8),
        "elevation_above_two_fixed_bearings_degrees": round(degrees(asin(elevation)), 8),
    }


def measure():
    fit = json.loads((CAUSALITY / "order-geometry.json").read_text())
    attachment = json.loads((HERE / "rank-attachment.json").read_text())
    home = attachment["observer_offset"]
    owners = attachment["nearest_landmark_test"]["landmarks_by_native_slot"]
    witness = fit["nonplanar_order_witness"]
    if owners[0] != witness["owner_given_nonzero_z"] or len(set([home, *owners])) != 4:
        raise ValueError("The three calibrated mouths must match the three first-version landmarks")
    points = {
        owner: np.array([x, y, 0.0]) for (owner, version), (_, x, y) in
        zip(fit["events_in_coordinate_order"], fit["flat_two_space_one_time_coordinates_t_x_y"], strict=True)
        if version == 1
    }
    rays = np.array([points[owner] - points[home] for owner in owners])
    ports = attachment["central_ingress_mouth_ids"]
    native = slow_gram()[np.ix_(ports, ports)]
    off_diagonal = -1 / sqrt(5)
    if not np.allclose(native, np.eye(3) * (1 - off_diagonal) + off_diagonal, atol=1e-12, rtol=0):
        raise ValueError("The selected port triple has a different response")

    comparisons = []
    for depth in [0, witness["chosen_z_chart_units"]]:
        placed = rays.copy()
        placed[0, 2] = depth
        lengths = np.linalg.norm(placed, axis=1)
        unit = placed / lengths[:, None]
        comparisons.append({"target_chart_range": float(lengths[0]), **angular_readouts(unit @ unit.T)})

    fixed_dot = int(rays[1] @ rays[2])
    squared_norm_product = int((rays[1] @ rays[1]) * (rays[2] @ rays[2]))
    # Exact held-pair test. The fixed-pair cosine squared is dot²/norm product.
    held_matches = fixed_dot < 0 and 5 * fixed_dot ** 2 == squared_norm_product
    if held_matches:
        raise ValueError("The fixed landmarks now agree with the native angle")
    # Under the direct-bearing hypothesis the unchanged horizontal dot product
    # with one fixed ray divided by its length equals the target range times q.
    angle_range = (rays[0] @ rays[1]) / (np.linalg.norm(rays[1]) * off_diagonal)
    return {
        "schema": "reciprocal-seam-v3.landmark-bearing.v1",
        "observer_offset": home, "landmarks_by_native_slot": owners,
        "central_mouth_ids": ports, "native_order_sha256": fit["source_order_uncompressed_sha256"],
        "native_port_labels_sha256": attachment["native_mouth_table_sha256"],
        "native_slow_response": angular_readouts(native), "chart_predictions": comparisons,
        "range_if_one_target_port_angle_were_a_sky_angle": round(float(angle_range), 8),
        "fixed_landmark_control": {
            "dot_product": fixed_dot, "product_of_squared_lengths": squared_norm_product,
            "native_cosine_squared": "1/5", "matches_native_sky_angle_exactly": held_matches,
        },
        "scope": "The three first-version receipts identify the mouths. The native slow Gram supplies their internal response correlations. Its interpretation as the physical sky-angle Gram fails the fixed-landmark control for these placements. A separate signed bearing relative to the plane of the two fixed landmarks would discriminate the placements, even without a physical length or a travel-time calibration. Its acquisition from observer measurements remains open.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = measure()
    if args.verify:
        if receipt != json.loads((HERE / "range-bearing.json").read_text()):
            raise ValueError("Landmark bearing result differs from the stored receipt")
    else:
        print(json.dumps(receipt, indent=2))
