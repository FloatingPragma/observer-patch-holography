"""Repeat the position readout and predict an independently moved observer's receipts."""

import argparse
import json
from math import acos, asin, cos, degrees, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .stationary_tag import LAMP, LENGTH, SHOTS, acquire

OUT = Path(__file__).with_name("stationary-tag-repeat.json")
SEED = 202612030714
EPS = sqrt(2 * log(2 * 4 * 2 * 2 * 19 / 0.01) / SHOTS)


def mean(counts):
    return 2 * np.asarray(counts) / SHOTS - 1


def angle(u, v):
    return degrees(acos(np.clip(u @ v, -1, 1)))


def fit(record, eps=EPS):
    """Infer range by bisection and direction from the reciprocal axis basis."""
    axes = mean(record["calibration_brights"]) / LAMP
    first, second, third = mean(record["radial_brights"])
    heads = mean(record["angular_brights"])
    assert first > eps
    qs = [(second + a * eps) / (first + b * eps) for a in (-1, 1) for b in (-1, 1)]

    def radius(q):
        return brentq(lambda r: 2 * cos(pi * r / LENGTH) - q, 0, LENGTH)

    r = radius(second / first)
    r_interval = [radius(max(qs)), radius(min(qs))]
    x, y, z = axes[:3]
    yz, zx, xy = np.cross(y, z), np.cross(z, x), np.cross(x, y)
    reciprocal = np.column_stack((yz, zx, xy)) / (x @ yz)
    intensity_vector = reciprocal @ heads[:3]
    n = intensity_vector / np.linalg.norm(intensity_vector)
    axis_error = 3 * eps / LAMP
    assert np.linalg.norm(reciprocal, 2) * axis_error < 1
    vector_error = np.linalg.norm(reciprocal, 2) * (
        sqrt(3) * eps + axis_error * (first + eps)
    )
    cone = asin(vector_error / (first - eps))
    # The remaining two channels were not used in the reconstruction.
    q = second / first
    third_error = eps * (q * q + 1) + (first + eps) * max(
        abs(t * t - q * q) for t in qs
    )
    assert abs(third - first * (q * q - 1)) <= third_error + eps
    fourth_error = (
        np.linalg.norm(axes[3]) * vector_error + (first + eps) * sqrt(3) * eps / LAMP
    )
    assert abs(heads[3] - axes[3] @ intensity_vector) <= fourth_error + eps
    position_bound = max(abs(r - q) for q in r_interval) + r * 2 * np.sin(cone / 2)
    return {
        "range": r,
        "range_interval": r_interval,
        "bearing": n.tolist(),
        "cone_degrees": degrees(cone),
        "position": (r * n).tolist(),
        "position_radius": position_bound,
        "held_third_and_fourth_pass": True,
    }


def change(before, after):
    r0, r1 = (row["range_interval"] for row in (before, after))
    a = angle(np.array(before["bearing"]), np.array(after["bearing"]))
    uncertainty = before["cone_degrees"] + after["cone_degrees"]
    return {
        "signed_range_change": [r1[0] - r0[1], r1[1] - r0[0]],
        "bearing_change_deg": [max(0, a - uncertainty), a + uncertainty],
    }


def held_ratios(point, uncertainty, records):
    """Predict five target ratios at B from A's position ball and B's survey."""
    radius = np.linalg.norm(point)
    assert uncertainty < min(radius, LENGTH - radius)
    ray = point / radius
    departure = 2 * np.sin(asin(uncertainty / radius) / 2)
    lamps = mean(records["calibration_brights"]) / LAMP
    first, second, _ = mean(records["radial_brights"])
    angular = mean(records["angular_brights"])
    expected = [
        [
            2 * cos(pi * (radius + offset) / LENGTH)
            for offset in (uncertainty, -uncertainty)
        ]
    ]
    for lamp in lamps:
        centre = lamp @ ray
        error = np.linalg.norm(lamp) * departure + sqrt(3) * EPS / LAMP
        expected.append([centre - error, centre + error])
    comparisons = []
    for (lo, hi), reading in zip(expected, [second, *angular], strict=True):
        endpoints = [
            (reading + a * EPS) / (first + b * EPS) for a in (-1, 1) for b in (-1, 1)
        ]
        measured = [min(endpoints), max(endpoints)]
        assert lo <= measured[1] and hi >= measured[0]
        comparisons.append({"predicted": [lo, hi], "measured": measured})
    return comparisons


def measure():
    rng = np.random.default_rng(SEED)
    n = np.array([0.6, 0.6, sqrt(0.28)])
    fixed = 3.25 * n
    initial_b = np.array([0.7, -0.4, 0.2])
    moved_b = np.array([-0.8, 1.1, 0.45])
    rotation = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    remount = np.array([[1, 0, 0], [0, 0.6, 0.8], [0, -0.8, 0.6]])
    arms = {
        "parked_reference_and_remount": (fixed, initial_b),
        "radial_motion": (4.15 * n, initial_b),
        "bearing_only": (fixed * [1, 1, -1], initial_b),
        "observer_moves_stationary_source": (fixed, moved_b),
    }
    panels = {}
    for label, (final, b_last) in arms.items():
        epochs = []
        for index, (source, b_origin) in enumerate(
            ((fixed, initial_b), (final, b_last))
        ):
            frame = remount if index == 1 else np.eye(3)
            relative_b = rotation @ (source - b_origin)
            a_records = acquire(
                np.linalg.norm(source),
                source / np.linalg.norm(source),
                0.67 - index * 0.13,
                frame,
                rng,
            )
            b_records = acquire(
                np.linalg.norm(relative_b),
                relative_b / np.linalg.norm(relative_b),
                0.62 - index * 0.09,
                np.eye(3),
                rng,
            )
            a = fit(a_records)
            # Freeze the prediction from A plus the independent survey before fitting B's counts.
            predicted_b = rotation @ (np.array(a["position"]) - b_origin)
            held = held_ratios(predicted_b, a["position_radius"], b_records)
            b = fit(b_records)
            residual = np.linalg.norm(predicted_b - b["position"])
            assert residual <= a["position_radius"] + b["position_radius"]
            for result, truth in ((a, source), (b, relative_b)):
                assert (
                    np.linalg.norm(result["position"] - truth)
                    < result["position_radius"]
                )
            epochs.append(
                {
                    "observed_from_a": a_records,
                    "withheld_from_b": b_records,
                    "fit_from_a": a,
                    "fit_from_b": b,
                    "b_survey_origin": b_origin.tolist(),
                    "predicted_b_position": predicted_b.tolist(),
                    "held_b_ratios_radial_then_four_signed_heads": held,
                    "held_b_position_error": residual,
                    "joint_position_error_radius": a["position_radius"]
                    + b["position_radius"],
                }
            )
        panels[label] = {
            "epochs": epochs,
            "change_from_a": change(*(e["fit_from_a"] for e in epochs)),
            "change_from_b": change(*(e["fit_from_b"] for e in epochs)),
        }
    for name in ("parked_reference_and_remount", "observer_moves_stationary_source"):
        control = panels[name]["change_from_a"]
        assert max(map(abs, control["signed_range_change"])) < 0.06
        assert control["bearing_change_deg"][1] < 4
    assert panels["radial_motion"]["change_from_a"]["signed_range_change"][0] > 0.8
    assert panels["bearing_only"]["change_from_a"]["bearing_change_deg"][0] > 60
    assert (
        panels["observer_moves_stationary_source"]["change_from_b"][
            "bearing_change_deg"
        ][0]
        > 15
    )
    return {
        "scope": "Two-observer repeat on commissioned target and lamp geometry. Same forward reader, fresh binary draws and independent reciprocal-axis reconstruction. The baseline and rotation are surveyed inputs, not recovered from native stock receipts.",
        "seed": SEED,
        "shots_per_setting": SHOTS,
        "joint_99_signed_mean_radius": EPS,
        "b_frame_rotation": rotation.tolist(),
        "withheld_b_positions_covered": sum(len(p["epochs"]) for p in panels.values()),
        "withheld_b_target_ratios_covered": sum(
            len(epoch["held_b_ratios_radial_then_four_signed_heads"])
            for panel in panels.values()
            for epoch in panel["epochs"]
        ),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    new = json.loads(json.dumps(measure(), allow_nan=False))
    if args.verify:
        assert new == json.loads(OUT.read_bytes())
        print(
            "Verified sixteen fresh source reconstructions and eight withheld second-observer positions."
        )
    else:
        print(json.dumps(new, indent=2))
