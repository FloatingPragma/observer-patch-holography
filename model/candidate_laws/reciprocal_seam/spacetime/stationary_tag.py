"""Test which observer readouts distinguish rest, radial motion and transverse motion."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, degrees, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RECORDS = HERE / "stationary-tag.json"
SHOTS = 1 << 22
LENGTH = 10
LAMP = 0.6
# There are 4 arms x 2 epochs x 19 binary outcomes.
EPSILON = sqrt(2 * log(2 * 152 / 0.01) / SHOTS)
HELD_ROW = np.array([1.0, 2.0, 3.0]) / sqrt(14)


def acquire(r, n, brightness, frame, rng):
    axes = np.vstack([frame, HELD_ROW])
    harmonic = [brightness * sin(j * pi * r / LENGTH) for j in (1, 2, 3)]
    # Three calibration lamps for each angular detector. Target readings use
    # fresh draws and share the radial brightness factor of the first mode.
    calibration = rng.binomial(SHOTS, (1 + LAMP * axes) / 2)
    radial = rng.binomial(SHOTS, (1 + np.array(harmonic)) / 2)
    angular = rng.binomial(SHOTS, (1 + harmonic[0] * (axes @ n)) / 2)
    return {
        "calibration_brights": calibration.tolist(),
        "radial_brights": radial.tolist(),
        "angular_brights": angular.tolist(),
    }


def signed(brights):
    return 2 * np.asarray(brights) / SHOTS - 1


def ratio_interval(x, y):
    assert y > EPSILON
    entries = [(x + a * EPSILON) / (y + b * EPSILON) for a in (-1, 1) for b in (-1, 1)]
    return min(entries), max(entries)


def decode(records):
    # Fit from modes 1 and 2 and three calibrated heads. Mode 3 and head 4
    # are withheld until after the fit. Known coordinates are not inputs.
    lamps = signed(records["calibration_brights"]) / LAMP
    b1, b2, b3 = signed(records["radial_brights"])
    angular = signed(records["angular_brights"])
    qlo, qhi = ratio_interval(b2, b1)
    assert -2 < qlo < qhi < 2
    radius = [LENGTH / pi * acos(q / 2) for q in (qhi, qlo)]
    r_central = LENGTH / pi * acos(b2 / (2 * b1))

    vector = np.linalg.solve(lamps[:3], angular[:3] / b1)
    # With true |u|=1, subtract the measured linear equations from the true
    # ones and bound the 3x3 axis matrix perturbation by its Frobenius norm.
    errors = [max(abs(u - v / b1) for u in ratio_interval(v, b1)) for v in angular[:3]]
    inverse_norm = np.linalg.norm(np.linalg.inv(lamps[:3]), 2)
    eps_a = 3 * EPSILON / LAMP
    assert min(np.linalg.svd(lamps[:3], compute_uv=False)) > eps_a
    vector_bound = inverse_norm * (np.linalg.norm(errors) + eps_a)
    bearing = vector / np.linalg.norm(vector)
    cone = degrees(asin(vector_bound))

    square_hi = max((b2 - EPSILON) ** 2, (b2 + EPSILON) ** 2)
    square_lo = (
        0.0 if abs(b2) <= EPSILON else min((b2 - EPSILON) ** 2, (b2 + EPSILON) ** 2)
    )
    third_range = [
        square_lo / (b1 + EPSILON) - (b1 + EPSILON),
        square_hi / (b1 - EPSILON) - (b1 - EPSILON),
    ]
    assert third_range[0] <= b3 + EPSILON and third_range[1] >= b3 - EPSILON
    held_y = float(lamps[3] @ vector)
    held_uncertainty = (
        np.linalg.norm(lamps[3]) * vector_bound + sqrt(3) * EPSILON / LAMP
    )
    head_lo, head_hi = ratio_interval(angular[3], b1)
    assert held_y - held_uncertainty <= head_hi and held_y + held_uncertainty >= head_lo
    return {
        "radius": r_central,
        "radius_interval": radius,
        "bearing": bearing.tolist(),
        "bearing_cone_degrees": cone,
        "radial_ratio": b2 / b1,
        "held_third_predicted_interval": third_range,
        "held_third_read": b3,
        "held_fourth_prediction": held_y,
        "held_fourth_radius": held_uncertainty,
        "held_fourth_measured_interval": [head_lo, head_hi],
    }


def test():
    rng = np.random.default_rng(202612030420)
    u = np.array([0.6, 0.6, sqrt(0.28)])
    reflected = u * [1, 1, -1]
    frame = np.array([[1, 0, 0], [0, 0.6, 0.8], [0, -0.8, 0.6]])
    arms = {
        "parked_brightness_changes": (3.25, u, 0.34, np.eye(3)),
        "parked_detector_axes_move": (3.25, u, 0.34, frame),
        "radial_motion": (4.15, u, 0.34, np.eye(3)),
        "angle_reflects_at_fixed_radius": (3.25, reflected, 0.52, np.eye(3)),
    }
    panels = {}
    for label, (r, n, brightness, axes) in arms.items():
        before, after = (
            acquire(3.25, u, 0.52, np.eye(3), rng),
            acquire(r, n, brightness, axes, rng),
        )
        a, b = decode(before), decode(after)
        for estimate, truth_r, truth_n in ((a, 3.25, u), (b, r, n)):
            assert (
                estimate["radius_interval"][0]
                <= truth_r
                <= estimate["radius_interval"][1]
            )
            assert (
                degrees(acos(np.clip(np.dot(truth_n, estimate["bearing"]), -1, 1)))
                <= estimate["bearing_cone_degrees"]
            )
        drift = [
            b["radius_interval"][0] - a["radius_interval"][1],
            b["radius_interval"][1] - a["radius_interval"][0],
        ]
        angle = degrees(acos(np.clip(np.dot(a["bearing"], b["bearing"]), -1, 1)))
        uncertainty = a["bearing_cone_degrees"] + b["bearing_cone_degrees"]
        panels[label] = {
            "before": before,
            "after": after,
            "fits": [a, b],
            "signed_radial_displacement_interval": drift,
            "angular_displacement_interval_degrees": [
                max(0.0, angle - uncertainty),
                angle + uncertainty,
            ],
        }
    for key in ("parked_brightness_changes", "parked_detector_axes_move"):
        assert max(map(abs, panels[key]["signed_radial_displacement_interval"])) < 0.06
        assert panels[key]["angular_displacement_interval_degrees"][1] < 4
    assert panels["radial_motion"]["signed_radial_displacement_interval"][0] > 0.8
    assert (
        panels["angle_reflects_at_fixed_radius"][
            "angular_displacement_interval_degrees"
        ][0]
        > 60
    )
    # Two signed views and all radial modes have an exact reflection alias
    # on the declared partial reader, even with unlimited trials.
    assert np.array_equal(u[:2], reflected[:2])
    audit_raw = (HERE / "material-fronts.json").read_bytes()
    audit = json.loads(audit_raw)
    return {
        "scope": "Commissioned, calibrated one-source reader on a 10-unit radial guide, with an externally supplied persistent tag. These simulated controls impose the signal response. They do not attach it to a native free stock.",
        "shot_count_per_setting": SHOTS,
        "joint_99_signed_mean_radius": EPSILON,
        "guide_length": LENGTH,
        "lamp_response": LAMP,
        "independent_fourth_head": HELD_ROW.tolist(),
        "partial_reader_reflection_alias": [
            "all radial modes",
            "first and second signed angular channels",
        ],
        "native_level202_material_audit": {
            "sha256": sha256(audit_raw).hexdigest(),
            "central_owner": audit["central_owner_offset"],
            "clocked_source_bookings": audit[
                "source_hands_with_exposures_and_all_four_click_bits_replayed"
            ],
            "second_material_endpoint_with_clock": audit[
                "bookings_with_hand_at_a_second_material_endpoint"
            ],
        },
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    d = json.loads(json.dumps(test()))
    if args.verify:
        assert d == json.loads(RECORDS.read_bytes())
        print(
            "Verified four two-epoch observer controls, held readers and the native receipt audit."
        )
    else:
        print(json.dumps(d, indent=2, allow_nan=False))
