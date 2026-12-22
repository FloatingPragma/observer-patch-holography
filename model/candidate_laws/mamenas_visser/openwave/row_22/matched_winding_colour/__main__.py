"""Read marked transport against a fixed electric winding reference."""

import argparse
import json
from itertools import combinations
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..winding_colour_reference.__main__ import (
    archive_panels, branch_instrument, followed_frames, graph_meters, visit_permutations,
)


OUT = Path(__file__).with_name("receipt.json")
PAIRS = tuple(combinations(range(3), 2))
SHOTS = 2**20
SEEDS = (4_329_081, 4_329_115)
LENGTH = 27
WINDINGS = (-1, 1)
CUBIC = np.exp(2j * np.pi / 3)
I3 = np.eye(3)
MODES = ("booked_return", "positive_plate", "conjugate_plate")
TOL = 3e-12


def probes():
    reads = {f"axis_{i}": v for i, v in enumerate(I3)}
    for i, j in PAIRS:
        reads[f"real_{i}{j}"] = (I3[i] + I3[j]) / sqrt(2)
        for sign, label in ((1, "positive"), (-1, "negative")):
            reads[f"{label}_{i}{j}"] = (I3[i] + sign * 1j * I3[j]) / sqrt(2)
    return reads


def winding_arms(direction, phase_index):
    amplitudes = np.exp(-2j * np.pi * phase_index * np.arange(LENGTH) / 3) / sqrt(LENGTH)
    parked = np.zeros(LENGTH + 2, dtype=complex)
    moved = parked.copy()
    parked[1:1 + LENGTH] = amplitudes
    moved[1 + direction:1 + direction + LENGTH] = amplitudes
    expected = (1 - 1 / LENGTH) * CUBIC ** (phase_index * direction)
    np.testing.assert_allclose(np.vdot(parked, moved), expected, atol=TOL, rtol=0)
    return parked, moved


def bright(wind, parked_mark, moved_mark):
    parked = np.kron(wind[0], parked_mark)
    moved = np.kron(wind[1], moved_mark)
    return np.array([np.linalg.norm(parked + phase * moved)**2 / 4 for phase in (1, -1j)])


def complex_read(plus):
    return complex(*(2 * np.asarray(plus) / SHOTS - 1))


def reconstruct(reads):
    out = np.zeros((3, 3), dtype=complex)
    for i in range(3):
        out[i, i] = reads[f"axis_{i}"]
    for i, j in PAIRS:
        symmetric = 2 * reads[f"real_{i}{j}"] - out[i, i] - out[j, j]
        antisymmetric = (reads[f"positive_{i}{j}"] - reads[f"negative_{i}{j}"]) / 1j
        out[i, j] = (symmetric + antisymmetric) / 2
        out[j, i] = (symmetric - antisymmetric) / 2
    return out


def complex_receipt(values):
    return np.round(np.stack((values.real, values.imag), axis=-1), 12).tolist()


def decode(calibration, modes, radius, relative):
    reference = complex_read(calibration)
    eps = 2 * sqrt(2) * radius / abs(reference)
    matrix_error = sqrt(19) * eps
    recovered = {}
    targets = (relative, CUBIC * I3, CUBIC.conjugate() * I3)
    for mode, target in zip(MODES, targets, strict=True):
        reads = {name: complex_read(counts) / reference for name, counts in modes[mode].items()}
        action = reconstruct(reads)
        mean = np.trace(action) / 3
        residual = np.linalg.norm(action - mean * I3) / sqrt(3)
        assert np.linalg.norm(action - target) / sqrt(3) <= matrix_error
        recovered[mode] = {
            "action_real_and_imaginary": complex_receipt(action),
            "mean_axis_imaginary_quadrature_interval": np.round([mean.imag - eps, mean.imag + eps], 12).tolist(),
            "distance_to_scalar_lower": round(max(0., residual - matrix_error), 12),
            "circular_imaginary_quadrature_difference_by_pair": [
                round((reads[f"positive_{i}{j}"] - reads[f"negative_{i}{j}"]).imag, 12)
                for i, j in PAIRS
            ],
        }
    return {
        "electric_overlap_real_and_imaginary": complex_receipt(np.asarray(reference)),
        "per_probe_complex_error": round(eps, 12),
        "per_action_normalized_frobenius_error": round(matrix_error, 12),
        "reads": recovered,
    }


def sample_bank(wind, parked, moved, rng, radius):
    blank = I3[0]
    calibration = rng.binomial(SHOTS, bright(wind, blank, blank)).tolist()
    modes = {}
    for mode, operator in zip(MODES, (moved, CUBIC * parked, CUBIC.conjugate() * parked), strict=True):
        modes[mode] = {name: rng.binomial(SHOTS, bright(wind, parked @ v, operator @ v)).tolist()
                       for name, v in probes().items()}
    return {"electric_reference_bright_counts": calibration, "bright_counts": modes,
            "decoded": decode(calibration, modes, radius, parked.T @ moved)}


def run():
    panels, archive = archive_panels()
    _, loads, divergence = graph_meters()
    permutations = visit_permutations()
    reads = len(panels) * len(WINDINGS) * len(SEEDS) * 2 * (1 + len(probes()) * len(MODES))
    radius = sqrt(2 * log(2 * reads / .01) / SHOTS)
    dates = []
    for day, direction, incoming, visits in panels:
        controls = {
            name: branch_instrument(incoming, visits, direction, arm, stock, permutations, loads, divergence)
            for name, arm, stock in (("marked_X", "dressed", "x"), ("marked_Y", "dressed", "y"),
                                     ("ordinary_X", "ordinary", "x"))
        }
        for stock in ("marked_X", "marked_Y"):
            read = controls[stock]
            assert read["return_with_oriented_face_displacement"] == 1 / 8
            assert max(read["Gauss_mismatch_by_appointment"]) == 0
        assert controls["marked_X"]["return_with_oriented_face_displacement_and_original_x"] == 1 / 8
        assert controls["marked_Y"]["return_with_oriented_face_displacement_and_original_x"] == 0
        assert controls["ordinary_X"]["return_with_oriented_face_displacement"] == 0
        parked, moved = (followed_frames(incoming, visits, move) for move in (False, True))
        clear_alignment = parked[1:] @ moved[1:].transpose(0, 2, 1)
        np.testing.assert_allclose(clear_alignment @ moved[1:], parked[1:], atol=TOL, rtol=0)
        relative = parked[0].T @ moved[0]
        np.testing.assert_allclose(relative.T @ relative, I3, atol=TOL, rtol=0)
        np.testing.assert_allclose(np.linalg.det(relative), 1, atol=TOL, rtol=0)
        hands = {}
        for hand in WINDINGS:
            wind = winding_arms(direction, hand)
            hands[str(hand)] = [sample_bank(wind, parked[0], moved[0],
                                            np.random.default_rng([seed, day, hand + 1]), radius)
                                for seed in SEEDS]
        dates.append({"sweep": day, "direction": direction, "visits": visits,
                      "qualified_dressed_apertures": controls,
                      "exact_relative_mark_action": np.round(relative, 12).tolist(), "hands": hands})
    held = dates[-1]
    for banks in held["hands"].values():
        for bank in banks:
            decoded = bank["decoded"]
            read = decoded["reads"]
            a, b = read["booked_return"]["mean_axis_imaginary_quadrature_interval"]
            assert -.015 < a < 0 < b < .015
            assert read["booked_return"]["distance_to_scalar_lower"] > .598
            assert read["positive_plate"]["mean_axis_imaginary_quadrature_interval"][0] > .851
            assert read["conjugate_plate"]["mean_axis_imaginary_quadrature_interval"][1] < -.852
            circular = read["booked_return"]["circular_imaginary_quadrature_difference_by_pair"][0]
            assert circular - 2 * decoded["per_probe_complex_error"] > 1.35
    return {"archive": archive, "source_owner_and_port": [6_396_870, 8],
            "offers_per_quadrature": SHOTS, "lab_seeds": SEEDS, "reference_levels": LENGTH,
            "simultaneous_99_signed_count_halfwidth": round(radius, 12), "dates": dates}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Matched winding and colour records differ from the receipt")
    print("Verified held marked transport against both calibrated electric winding references.")
