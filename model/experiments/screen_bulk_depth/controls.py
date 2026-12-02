"""Clocked product-wave controls on the native spherical gateway dual graphs.

From reverse-engineering-reality, run:
    python -m model.experiments.screen_bulk_depth.controls --out /tmp/depth-controls.json

The geometry is native. The radial interval, wave law, clock and detector
couplings are supplied for a positive comparator and its matched negative.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import federation

CLOCK_STEP = 0.075
CLOCK_TICKS = np.arange(193)
CLOCK_TIMES = CLOCK_TICKS * CLOCK_STEP
TRAIN_END = 85
CALIBRATION_LINES = [(0, 0), (0, 1), (1, 0)]
HELD_LINE = (1, 1)
RADIAL_LEVELS = np.array([1.0, 4.0])
DETECTOR_GAIN = np.array([0.46, 0.37])
MIXED_SOURCE_ANGULAR = np.array([0.8, 0.6])
MIXED_DETECTOR_ANGULAR = np.array([0.6, -0.8])
MIXED_SOURCE_RADIAL = np.array([0.6, 0.8])
MIXED_DETECTOR_RADIAL = np.array([0.8, 0.6])


def native_angular_modes(level):
    """Fix two probe modes by projecting the first root-face mask."""
    board = federation(level)
    adjacency = np.zeros((board.cells, board.cells))
    for left_port, right_port in board.external:
        left, right = left_port // 12, right_port // 12
        adjacency[left, right] = adjacency[right, left] = 1.0
    np.testing.assert_array_equal(adjacency.sum(axis=1), 3.0)
    laplacian = (np.diag(adjacency.sum(axis=0)) - adjacency) * 4**level
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    first_nonzero = eigenvalues[eigenvalues > 1e-9][0]
    triplet = eigenvectors[:, np.isclose(eigenvalues, first_nonzero, rtol=0, atol=1e-8)]
    root_face = np.arange(board.cells) < 4**level
    first = triplet @ (triplet.T @ root_face)
    first /= np.linalg.norm(first)
    zero = np.ones(board.cells) / np.sqrt(board.cells)
    modes = np.stack((zero, first), axis=1)
    np.testing.assert_allclose(modes.T @ modes, np.eye(2), atol=2e-13)
    projected = modes.T @ laplacian @ modes
    np.testing.assert_allclose(laplacian @ modes, modes @ projected, atol=5e-12)
    return board.cells, projected


def response(omega, gain, times):
    return gain * np.sin(omega * times) / omega


def acquire(angular, second_branch_speed):
    """Generate paired pulse/sham click records. No frequencies leave the instrument."""
    records = np.empty((2, 2, len(CLOCK_TIMES)))
    for radial, speed in enumerate((1.0, second_branch_speed)):
        generator = speed * angular + RADIAL_LEVELS[radial] * np.eye(2)
        vals, directions = np.linalg.eigh(generator)
        omega = np.sqrt(vals)
        for probe in range(2):
            weights = directions[probe, :] ** 2
            moved = response(omega[:, None], DETECTOR_GAIN[radial], CLOCK_TIMES)
            records[probe, radial] = weights @ moved
    mixed_weights = np.outer(MIXED_SOURCE_ANGULAR * MIXED_DETECTOR_ANGULAR,
                             MIXED_SOURCE_RADIAL * MIXED_DETECTOR_RADIAL)
    mixed_mean = np.einsum("ar,art->t", mixed_weights, records)

    def click_menu(signal):
        return {
            "positive_impulse_plus_click": (1 + signal) / 2,
            "negative_impulse_plus_click": (1 - signal) / 2,
            "sham_plus_click": np.full_like(signal, 0.5),
        }

    return click_menu(records), click_menu(mixed_mean)


def measure_signed(click_menu):
    """An outcome difference of complete, sign-reversed binary click records."""
    upward = click_menu["positive_impulse_plus_click"]
    downward = click_menu["negative_impulse_plus_click"]
    sham = click_menu["sham_plus_click"]
    if not np.all((0 <= upward) & (upward <= 1) & (0 <= downward) & (downward <= 1)):
        raise ValueError("The supplied detector exceeds its calibrated range")
    np.testing.assert_allclose((upward + downward) / 2, sham, atol=2e-16)
    return upward - downward


def decode_line(times, observations):
    """Recover a one-line recurrence and its gain from the sampled time series."""
    mid = observations[1:-1]
    cosine = np.dot(mid, observations[2:] + observations[:-2]) / (2 * np.dot(mid, mid))
    omega = np.arccos(cosine) / (times[1] - times[0])
    basis = response(omega, 1.0, times)
    gain = np.dot(basis, observations) / np.dot(basis, basis)
    residual = np.max(np.abs(gain * basis - observations))
    return float(omega), float(gain), float(residual)


def reconstruct(level_records):
    train = slice(0, TRAIN_END)
    held = slice(TRAIN_END, None)
    base_data = measure_signed(level_records[0][1])
    calibration = {
        line: decode_line(CLOCK_TIMES[train], base_data[line][train])
        for line in CALIBRATION_LINES
    }
    fixed_zero, fixed_one = calibration[0, 0][0], calibration[0, 1][0]
    fixed_gap = fixed_one**2 - fixed_zero**2
    gains = np.array([calibration[0, 0][1], calibration[0, 1][1]])
    fixed_radial_length = np.pi / fixed_zero
    mixed_weights = np.outer(MIXED_SOURCE_ANGULAR * MIXED_DETECTOR_ANGULAR,
                             MIXED_SOURCE_RADIAL * MIXED_DETECTOR_RADIAL)
    results = []
    for level, (owners, records, mixed) in enumerate(level_records):
        signed = measure_signed(records)
        measured_mixed = measure_signed(mixed)
        lower, _, lower_model_residual = decode_line(CLOCK_TIMES[train], signed[1, 0][train])
        predicted_upper = np.sqrt(lower**2 + fixed_gap)

        # Keep the upper branch out of model identification and use it only here.
        observed_upper, _, upper_model_residual = decode_line(CLOCK_TIMES[held], signed[HELD_LINE][held])
        fixed_lines = np.array([[fixed_zero, fixed_one], [lower, predicted_upper]])
        predicted = response(fixed_lines[..., None], gains[None, :, None], CLOCK_TIMES[held])
        predicted_mixed = np.einsum("ar,art->t", mixed_weights, predicted)
        error = predicted_upper**2 - observed_upper**2
        results.append({
            "level": level,
            "native_observers": owners,
            "calibrated_lower_branch_frequency": lower,
            "predicted_held_fourth_frequency": predicted_upper,
            "observed_held_fourth_frequency": observed_upper,
            "prediction_minus_observation_squared_frequency": error,
            "max_held_pure_signed_response_error": float(np.max(np.abs(predicted - signed[:, :, held]))),
            "max_held_mixed_signed_response_error": float(np.max(np.abs(predicted_mixed - measured_mixed[held]))),
            "max_held_mixed_plus_click_probability_error": float(np.max(np.abs(predicted_mixed - measured_mixed[held])) / 2),
            "single_line_sample_model_residuals": [lower_model_residual, upper_model_residual],
        })
    return {
        "level_0_three_training_frequencies": [calibration[line][0] for line in CALIBRATION_LINES],
        "level_0_fixed_gains": gains.tolist(),
        "level_0_radial_interval_from_first_line": fixed_radial_length,
        "level_0_fixed_squared_frequency_offset": fixed_gap,
        "fourth_line_acceptance_squared_frequency_error": 1e-8,
        "held_amplitude_acceptance_max_absolute_signed_error": 1e-8,
        "boards": results,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path(__file__).with_name("control_results.json"))
    args = cli.parse_args()
    geometries = [native_angular_modes(level) for level in range(3)]
    series = {}
    for name, other_speed in (("separable", 1.0), ("branch_dependent_angular", 1.4)):
        series[name] = [(owners, *acquire(angular, other_speed)) for owners, angular in geometries]
    results = {name: reconstruct(records) for name, records in series.items()}
    pos, neg = results["separable"], results["branch_dependent_angular"]
    np.testing.assert_allclose(pos["level_0_three_training_frequencies"],
                               neg["level_0_three_training_frequencies"], atol=2e-13)
    for p, n in zip(pos["boards"], neg["boards"]):
        assert abs(p["prediction_minus_observation_squared_frequency"]) < 1e-8
        assert p["max_held_mixed_signed_response_error"] < 1e-8
        assert abs(n["prediction_minus_observation_squared_frequency"]) > 0.01
        assert n["max_held_mixed_signed_response_error"] > 0.01

    args.out.write_text(json.dumps({
        "measurement": "Exact synthetic Bernoulli click probabilities at each supplied clock reading, not finite-shot counts",
        "per_run_clock_readings": len(CLOCK_TIMES),
        "per_line_level_0_training_count": TRAIN_END,
        "held_readings_per_menu_and_level": len(CLOCK_TIMES) - TRAIN_END,
        "same_acquisition": "Two supplied angular profiles and two supplied radial probe masks. Fixed mixed detector coefficients. Positive and negative impulses plus a silent arm",
        "refinements": "The clock unit, radial squared-frequency offset and gains are fixed from level 0. At each refined level only the first radial line on the second angular mode is calibrated using its training readings",
        "positive_source": "scaled native gateway Laplacian on both supplied Dirichlet radial branches, whose squared frequencies at zero angular wavenumber are 1 and 4",
        "negative_source": "same probes and radial operator, with angular coefficient 1.4 on the second radial branch only",
        "results": results,
    }, indent=2) + "\n")
    print(args.out)


if __name__ == "__main__":
    main()
