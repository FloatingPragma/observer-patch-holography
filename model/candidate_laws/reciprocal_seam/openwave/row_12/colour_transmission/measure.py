"""Compare twelve local colour turns at a single receiver on one three-stock reference."""

import argparse
import json
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from model.experiments.joined_seam.current_epoch import CELL_SEAMS, oriented_cell_frames
from ...row_02.defect_comparison.blind_spectroscopy.phase_access import port_pulses
from ...row_13.grouping_records.exterior import exchange, selected_path

HERE = Path(__file__).parent
SHOTS = 65536
SEED = 202612102


def colour_ports():
    frames = [np.asarray(matrix.evalf(), dtype=float).T for matrix in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    turns = port_pulses(frames, np.pi)
    projectors = [(np.eye(3) - turns[port, 1][0]) / 2 for port in range(12)]
    return frames, np.asarray(projectors)


def common_reference():
    state = np.zeros((3, 3, 3), complex)
    for word in permutations(range(3)):
        inversions = sum(word[i] > word[j] for i, j in combinations(range(3), 2))
        state[word] = (-1) ** inversions / np.sqrt(6)
        labels = tuple(i + 1 for i in word)
        for edge in range(2):
            transformed, flux = exchange((labels, (0, 0)), edge)
            assert transformed[edge] == labels[edge + 1] and flux == (0, 0)
    return state


def local_record(state, readouts):
    amplitude = state.reshape(9, 3).T
    local = amplitude @ amplitude.conj().T
    return np.einsum("pij,ji->p", readouts, local).real


def bank(reference, frames, meters, angle, exposures):
    turns = port_pulses(frames, angle)
    table = np.empty((2, 12, 12))
    for k, sign in enumerate((1, -1)):
        for port in range(12):
            state = np.einsum("ai,ijk->ajk", turns[port, sign][0], reference)
            for edge, action in enumerate(exposures):
                state = (np.cos(action / 2) * state +
                         1j * np.sin(action / 2) * state.swapaxes(edge, edge + 1))
            table[k, port] = local_record(state, meters)
    return np.clip(table, 0, 1)


def ordered_word_test(reference, frames, meters, rng):
    """Predict in the source eigenbasis, then acquire on the full three-stock fixture."""
    turns = port_pulses(frames, np.pi / 2)
    a, b = min(tuple(sorted(edge)) for edge in CELL_SEAMS)
    sequence = (turns[b, 1][0] @ turns[a, 1][0], turns[a, 1][0] @ turns[b, 1][0])
    forecasts, acquisitions = [], []
    for source in sequence:
        diagonal, eigenbasis = schur(source, output="complex")
        z = np.diag(diagonal)
        np.testing.assert_allclose(diagonal, np.diag(z), atol=2e-13)
        probabilities = np.zeros(3)
        for i, j, k in permutations(range(3)):
            probabilities[k] += abs((1 - 1j) * z[i] - 1j * z[j] - z[k]) ** 2 / 24
        density = (eigenbasis * probabilities) @ eigenbasis.conj().T
        forecasts.append(np.einsum("pij,ji->p", meters, density).real)

        trial = np.einsum("ai,ijk->ajk", source, reference)
        for edge in (0, 1):
            trial = (trial + 1j * trial.swapaxes(edge, edge + 1)) / np.sqrt(2)
        acquisitions.append(local_record(trial, meters))
    np.testing.assert_allclose(forecasts, acquisitions, atol=2e-13)
    contrast = forecasts[0] - forecasts[1]
    # Fix the analyzer from the predicted probabilities, before sampling the two arms.
    # Round only for a stable choice among symmetry-related tied ports.
    detector = int(np.argmax(abs(contrast).round(12)))
    clicks = [int(rng.binomial(SHOTS, arm[detector])) for arm in acquisitions]
    measured = (clicks[0] - clicks[1]) / SHOTS
    radius = float(np.sqrt(np.log(2 / .01) / SHOTS))
    assert abs(measured - contrast[detector]) < radius < abs(measured)
    return {"source_ports": [int(a), int(b)], "detector_port": detector,
            "forecast_forward_minus_reverse": round(float(contrast[detector]), 8),
            "forward_reverse_clicks": clicks, "measured_difference": round(measured, 8),
            "separate_99_percent_error_radius": round(radius, 8)}


def matched_reference_controls(frames, meters, selected, reference):
    """Full density-operator check on preparations with the same one-body marginals."""
    turns = port_pulses(frames, np.pi / 2)
    indices = np.arange(27).reshape((3, 3, 3))
    identity = np.eye(27)
    swaps = [identity[indices.swapaxes(i, i + 1).ravel()] for i in (0, 1)]
    dwell = (identity + 1j * swaps[1]) @ (identity + 1j * swaps[0]) / 2
    detectors = [np.kron(np.eye(9), p) for p in meters]
    vector = reference.ravel()
    rivals = {
        "singlet": np.outer(vector, vector.conj()),
        "dephased_distinct_colours": np.diag(abs(vector) ** 2),
        "symmetric_distinct_colours": np.outer(abs(vector), abs(vector)),
    }

    def read(source, rho):
        evolution = dwell @ np.kron(source, np.eye(9))
        final = evolution @ rho @ evolution.conj().T
        return np.array([np.trace(final @ effect).real for effect in detectors])

    a, b = selected["source_ports"]
    fwd = turns[b, 1][0] @ turns[a, 1][0]
    rev = turns[a, 1][0] @ turns[b, 1][0]
    result = {}
    for label, density in rivals.items():
        response = np.array([read(turns[i, 1][0], density) - read(turns[i, -1][0], density) for i in range(12)])
        held = (read(fwd, density) - read(rev, density))[selected["detector_port"]]
        result[label] = {"response_rank": int(np.linalg.matrix_rank(response, tol=1e-10)),
                         "order_contrast_on_selected_port": round(float(held), 8)}
    assert result["singlet"]["order_contrast_on_selected_port"] == selected["forecast_forward_minus_reverse"]
    return result


def report():
    custodian = selected_path()
    frames, meters = colour_ports()
    reference = common_reference()
    half = np.pi / 2
    gram = ((1 + frames[0] @ frames[0].T) / 2) ** 2 - 1 / 3
    eigenvalues = np.linalg.eigvalsh(gram)
    np.testing.assert_allclose(eigenvalues, [0] * 4 + [0.4] * 5 + [2] * 3, atol=2e-13)

    rng = np.random.default_rng(SEED)
    records, contrasts = {}, {}
    for label, angle in (("calibration", half), ("held", np.pi / 6)):
        exact = bank(reference, frames, meters, angle, (half, half))
        np.testing.assert_allclose(exact[0] - exact[1], np.sin(angle) * gram, atol=2e-13)
        counts = rng.binomial(SHOTS, exact)
        observed = (counts[0] - counts[1]) / SHOTS
        contrasts[label] = observed
        records[label] = {
            "positive_clicks_by_source_then_detector": counts[0].tolist(),
            "negative_clicks_by_source_then_detector": counts[1].tolist(),
            "smallest_of_first_eight_singular_values": round(float(np.linalg.svd(observed, compute_uv=False)[7]), 8),
        }

    # Two independent binomial means per difference. Cover both 12 x 12 banks jointly.
    radius = float(np.sqrt(np.log(2 * 288 / .01) / SHOTS))
    calibration = contrasts["calibration"]
    held = contrasts["held"]
    singular = np.linalg.svd(calibration, compute_uv=False)
    held_error = float(np.max(np.abs(held - calibration / 2)))
    assert singular[7] > 12 * radius and held_error < 1.5 * radius
    controls = {}
    for label, actions in (("first_link_idle", (0, half)), ("second_link_idle", (half, 0)),
                           ("two_full_swaps", (np.pi, np.pi))):
        probability = bank(reference, frames, meters, half, actions)
        np.testing.assert_allclose(probability, 1 / 3, atol=2e-13)
        controls[label] = "all 288 click probabilities equal one third"

    # Erase all correlations while preserving the three local density matrices.
    # Run all 27 components for the first signed port, which has the largest diagonal contrast.
    raw = port_pulses(frames, half)
    product = []
    for sign in (1, -1):
        mean = 0
        for basis_word in np.ndindex(3, 3, 3):
            pure = np.zeros_like(reference)
            pure[basis_word] = 1
            pure = np.einsum("ai,ijk->ajk", raw[0, sign][0], pure)
            for edge in (0, 1):
                pure = (pure + 1j * pure.swapaxes(edge, edge + 1)) / np.sqrt(2)
            mean += local_record(pure, meters)[0] / 27
        product.append(float(mean))
    np.testing.assert_allclose(product, 1 / 3, atol=2e-13)
    ordered = ordered_word_test(reference, frames, meters, rng)
    return {
        "fixture": custodian,
        "shots_per_sign_source_detector": SHOTS,
        "seed": SEED,
        "probability_difference_radius_joint99": round(radius, 9),
        "rank_eight_lower_margin": round(float(singular[7] - 12 * radius), 8),
        "held_max_absolute_error_from_half_calibration": round(held_error, 8),
        "held_joint_error_limit": round(1.5 * radius, 8),
        "controls": {**controls, "uncorrelated_product_diagonal_plus_minus": [round(x, 9) for x in product]},
        "banks": records,
        "held_ordered_word": ordered,
        "matched_reference_controls": matched_reference_controls(frames, meters, ordered, reference),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(report(), indent=2) + "\n"
    out = HERE / "readings.json"
    if args.write:
        out.write_text(receipt)
    elif receipt != out.read_text():
        raise RuntimeError("The replay differs from the stored receiver record.")
    else:
        print("Verified both colour detector banks and the three parked and permutation controls.")
