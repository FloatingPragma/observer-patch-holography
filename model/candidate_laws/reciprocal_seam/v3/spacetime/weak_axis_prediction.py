"""Predict the withheld active Z analyzer from recorded original-partner spin products."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...openwave.row_30.cross_level import check_digest, require


HERE = Path(__file__).resolve().parent


def compare(settings, joint):
    counts = np.bincount(4 * settings + joint, minlength=157 * 3 * 3 * 4).reshape(157, 3, 3, 4)
    n = counts.sum(axis=3)
    require(np.all(n > 0), "Missing native measurement at a registered setting")
    same = counts[..., 0] + counts[..., 3]
    mean = 2 * same / n - 1
    predicted = -np.cross(mean[:, 0], mean[:, 1])
    observed, weight = mean[:, 2], n[:, 2]

    def rms(candidate):
        return float(np.sqrt(np.average((candidate - observed) ** 2, weights=weight)))

    # Give a rival access even to the held readings when choosing its in-plane point.
    # The distance is in the weighted norm defined by the actual counts at each axis.
    normal = predicted / np.linalg.norm(predicted, axis=1)[:, None]
    projection_residual = (normal * observed).sum(axis=1) ** 2 / (normal ** 2 / weight).sum(axis=1)
    return {
        "training_pairs": int(n[:, :2].sum()),
        "held_active_z_pairs": int(weight.sum()),
        "comparison_cells": int(weight.size),
        "pairs_per_setting_min_max": [int(n.min()), int(n.max())],
        "count_weighted_rms_signed_correlation_error": {
            "negative_cross_product": rms(predicted),
            "positive_cross_product": rms(-predicted),
            "uncorrelated": rms(np.zeros_like(predicted)),
            "best_point_in_measured_x_y_plane_using_held_readings":
                float(np.sqrt(projection_residual.sum() / weight.sum())),
        },
    }


def audit(folder):
    reference = json.loads((HERE / "material-fronts.json").read_text())["material_sha256"]
    for name in ("rows.u8", "neighbors.u32", "core-mask.u8"):
        check_digest(folder / name, reference[name])
    rows = np.memmap(folder / "rows.u8", mode="r", dtype="u1").reshape(-1, 48)
    peers = np.memmap(folder / "neighbors.u32", mode="r", dtype="<u4").reshape(-1, 3)
    mask = np.memmap(folder / "core-mask.u8", mode="r", dtype="u1")
    sources = np.flatnonzero((mask == 1) & (rows[:, 2] == 2) & (rows[:, 22] == 1))
    active = rows[sources]
    require(np.all(active[:, 3] < 3) and np.all(active[:, 23] < 3) and np.all(active[:, 24] == 30),
            "Unexpected original-partner, booking or chart")
    partners = peers[sources, active[:, 3]]
    booked = peers[sources, active[:, 23]]
    require(np.all(partners < len(rows)) and np.all(booked < len(rows)), "Uncovered material endpoint")
    held = rows[partners]
    require(np.all(held[:, 3] < 3) and np.array_equal(peers[partners, held[:, 3]], sources),
            "Original partner failed reciprocal enrollment")
    return_slot = peers[booked] == sources[:, None]
    require(np.all(return_slot.sum(1) == 1), "Ambiguous booked receiver slot")
    axes = active[:, 34].astype(np.int64)
    trials = active[:, 29].astype(np.int64)
    require(np.all(axes % 4 < 3) and np.all(axes // 4 < 3) and np.all(trials < 157),
            "Malformed native analyzer record")
    require(np.array_equal(held[:, 45], axes // 4) and np.all(held[:, 46] < 4) and
            np.all(active[:, 35:37] < 4), "Malformed original-partner outcomes")
    paired = []
    for arm, byte in enumerate((35, 36)):
        held_bit = (held[:, 46] >> arm) & 1
        own_bit = active[:, byte] & 1
        joint = own_bit + 2 * held_bit
        require(np.array_equal(joint, active[:, byte]), "Original partner disagrees with source receipt")
        paired.append(joint)
    active_copy = 16 + 2 * (paired[0] & 1) + (paired[1] & 1)
    require(np.array_equal(rows[booked, 37 + np.argmax(return_slot, axis=1)], active_copy),
            "Booked receiver disagrees with source")
    settings = (trials * 3 + axes % 4) * 3 + axes // 4
    return {
        "source": "Reciprocal Seam v3 Level-202 radius-3000 certified core",
        "scope": "Native comparison of the internal weak analyzer on matched bookings. Each owner pair contributes one setting per arm. Physical spatial positions and a common proper-clock coordinate are absent from the prediction.",
        "selection": "Every certified reporting owner with a granted source booking and its original formed partner",
        "formed_pair_bookings": int(len(active)),
        "signed_chart": 30,
        "pulse_settings": 157,
        "formula": "C_ij is the mean of the active sign times its enrolled partner sign. The specified rotated singlet has C=-R with R proper orthogonal. After measuring the active X and Y rows, predict C_Z=-C_X cross C_Y independently at every pulse setting.",
        "outward": compare(settings, paired[0]),
        "chart_corrected": compare(settings, paired[1]),
        "input_sha256": {name: reference[name] for name in ("rows.u8", "neighbors.u32", "core-mask.u8")},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(audit(args.material), indent=2) + "\n"
    if args.verify:
        require(result == (HERE / "weak-axis-prediction.json").read_text(), "Archive score differs")
    else:
        print(result, end="")
