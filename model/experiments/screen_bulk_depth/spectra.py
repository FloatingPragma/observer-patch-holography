"""Test one clocked angular-by-depth dictionary for the native blank seam."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from scipy.sparse import diags

from model.executable_model.carrier import federation


KAPPA = 8
SAMPLES = 8192
STEP = 0.24
SMALL_WAIT = 1 / 2048
WINDOWS = ((0.0, 5.25), (7.75, 14.25))


def clock_reads(times):
    """An isolated one-stock contact reads two quadratures of exchange time."""
    shots = np.stack(((1 + np.cos(times)) / 2, (1 + np.sin(times)) / 2))
    angles = np.unwrap(np.arctan2(2 * shots[1] - 1, 2 * shots[0] - 1))
    return shots, angles


def ramsey(z):
    """Read +, − and quiet on separate X/Y cohorts with a stationary reference."""
    power = abs(z)**2
    quiet = (1 - power) / 2
    return np.stack([np.stack(((1 + power + 2 * axis) / 4,
                               (1 + power - 2 * axis) / 4, quiet))
                     for axis in (z.real, z.imag)])


def read_ramsey(probs):
    return (probs[0, 0] - probs[0, 1]) + 1j * (probs[1, 0] - probs[1, 1])


def windows(board, level):
    adjacency = np.zeros((board.cells, board.cells))
    gate = np.zeros(board.n, dtype=bool)
    for a, b in board.external:
        ia, ib = a // 12, b // 12
        adjacency[ia, ib] = adjacency[ib, ia] = 1
        gate[[a, b]] = True
    assert np.all(adjacency.sum(axis=1) == 3) and np.all(gate.reshape(-1, 12).sum(axis=1) == 3)
    # Infer angular shapes from the declared neighbour read, without flight data.
    angular_eigen, angular_basis = eigh(3 * np.eye(board.cells) - adjacency)
    low_band = angular_basis[:, np.isclose(angular_eigen, angular_eigen[1], atol=1e-9, rtol=1e-9)]
    root_zero = (np.arange(board.cells) < 4**level).astype(float)
    dipole = low_band @ (low_band.T @ root_zero)
    if np.linalg.norm(dipole) < 1e-8:
        raise ValueError("The marked macroface fails to select an angular mode")
    angular = np.stack((np.ones(board.cells) / np.sqrt(board.cells), dipole / np.linalg.norm(dipole)))
    depth = np.stack((~gate / 3.0, gate / np.sqrt(3)))
    profiles = (np.repeat(angular, 12, axis=1)[:, None, :] * depth[None, :, :]).reshape(4, board.n)
    np.testing.assert_allclose(profiles @ profiles.T, np.eye(4), atol=1e-12)
    return profiles, gate, angular_eigen[1], low_band.shape[1]


def estimate_line(time, observed, band):
    """Fit the strongest Hann-weighted line from signed detector records."""
    win = np.hanning(len(time))
    power = abs(np.fft.ifft(win * observed))
    omega = np.arange(len(time)) * (2 * np.pi / (time[1] * len(time)))
    inside = np.flatnonzero((omega >= band[0]) & (omega < band[1]))
    index = inside[np.argmax(power[inside])]
    spacing = omega[1]
    highest = omega[index]

    def response(freq):
        return np.sum(win * observed * np.exp(1j * freq * time)) / win.sum()

    fit = minimize_scalar(lambda freq: -abs(response(freq)),
                          bounds=(max(0, highest - spacing), highest + spacing),
                          method="bounded", options={"xatol": 1e-12})
    if not fit.success:
        raise ValueError("Detector line resolution failed")
    return fit.x, response(fit.x)


def synthesize(time, energies, weights):
    out = np.empty((len(weights), len(time)), dtype=complex)
    for start in range(0, len(time), 256):
        chosen = time[start:start + 256]
        out[:, start:start + len(chosen)] = weights @ np.exp(-1j * energies[:, None] * chosen)
    return out


def curvature_test(board, hamiltonian, eigs, rotation, gate):
    """Hold out one mixed angular/depth record that the product forces to zero."""
    sender, receiver = board.external[0]
    i, j = sender // 12, receiver // 12
    select = np.arange(board.n) // 12
    launch = ((select == i) & gate) / np.sqrt(3)
    detector = ((select == j) & ~gate) / 3
    signed = synthesize(np.array([0., SMALL_WAIT]), eigs,
                        np.array([(launch @ rotation) * (detector @ rotation)]))[0]
    detector_records = ramsey(signed)
    observed = read_ramsey(detector_records).real
    estimate = -2 * (observed[1] - observed[0]) / SMALL_WAIT**2
    # This Taylor bound uses the measured-band width of this blank primitive.
    floor = SMALL_WAIT**2 * 14**4 / 12
    prediction = float(detector @ (hamiltonian @ (hamiltonian @ launch)))
    assert abs(estimate - prediction) <= floor + 2e-8
    assert abs(float(detector @ (hamiltonian @ launch))) < 1e-13
    return {
        "sending_observer": i, "receiving_observer": j,
        "near_depth_to_far_depth": True,
        "phase_clock_wait": SMALL_WAIT,
        "ramsey_plus_minus_quiet": detector_records.tolist(),
        "estimated_held_squared_frequency_moment_cross_record": estimate,
        "absolute_remainder_bound": floor + 2e-8,
        "exact_blank_generator_cross_moment_check": prediction,
        "separable_product_cross_moment_prediction": 0.0,
    }


def run_board(board, level, save):
    profiles, gates, angular, multiplicity = windows(board, level)
    # One-stock restriction of the isolated blank contact summed on the native
    # open graph, compared against a parked five-contrast phase reference.
    blank = 0.5 * board.laplacian() + diags(KAPPA * (board.degree - 5))
    eigs, rotation = eigh(blank.toarray(), driver="evd")
    if abs(eigs[0]) < 1e-11:
        eigs[0] = 0.0
    assert eigs.min() >= -1e-12 and eigs.max() < 14 + 1e-10
    weights = abs(profiles @ rotation)**2
    np.testing.assert_allclose(weights.sum(axis=1), 1., atol=1e-12)
    intervals = np.arange(SAMPLES) * STEP
    clock, read_time = clock_reads(intervals)
    assert np.max(abs(read_time - intervals)) < 1e-8
    observations = ramsey(synthesize(intervals, eigs, weights))
    assert observations.min() >= -1e-10
    np.testing.assert_allclose(observations.sum(axis=1), 1., atol=1e-12)
    traces = np.stack(
        [read_ramsey(observations[:, :, row]) for row in range(4)]
    )
    # Decoder uses only record quadratures. Calibrate three cells of the rectangle
    # before looking at any held frequency or visibility.
    training = [estimate_line(read_time, traces[row], WINDOWS[row % 2]) for row in range(3)]
    w00, w01, w10 = [x[0] for x in training]
    w11_predicted = np.sqrt(w10**2 + w01**2 - w00**2)
    w11, gain11 = estimate_line(read_time, traces[3], WINDOWS[1])
    coarse = [estimate_line(read_time[:SAMPLES//2], traces[row, :SAMPLES//2],
                            WINDOWS[row % 2])[0] for row in range(4)]
    t_held = STEP * (0.5 + np.arange(128))
    actual = ramsey(synthesize(t_held, eigs, weights[3:])[0])
    held = ramsey(training[1][1] * np.exp(-1j * w11_predicted * t_held))
    curve = curvature_test(board, blank, eigs, rotation, gates)
    fname = f"level{level}_observer_records.npz"
    np.savez_compressed(save / fname, isolated_clock_sign_probabilities=clock,
                        signed_detector_probabilities=observations,
                        held_detector_probabilities=actual,
                        predicted_held_detector_probabilities=held)
    return {
        "level": level, "native_observers": board.cells, "physical_ports": board.n,
        "first_angular_incidence_eigenvalue": angular,
        "first_angular_incidence_multiplicity": multiplicity,
        "estimated_lines_u0interior_u0gateway_u1interior_u1gateway": [w00,w01,w10,w11],
        "held_gateway_dipole_line_predicted": w11_predicted,
        "held_gateway_dipole_line_absolute_error": abs(w11-w11_predicted),
        "half_record_line_estimates": coarse,
        "line_visibility": [abs(x[1]) for x in training] + [abs(gain11)],
        "held_maximum_outcome_probability_error": float(abs(held-actual).max()),
        "held_mean_total_variation_over_times_axis_banks": float(abs(held-actual).sum(axis=1).mean()/2),
        "clock_maximum_unwrapping_error": float(abs(read_time-intervals).max()),
        "mixed_record_curvature_control": curve,
        "records": fname,
    }


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--levels", nargs="+", type=int, default=[0,1,2], choices=[0,1,2])
    args.add_argument("--out", type=Path, required=True)
    a = args.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    result = []
    for level in a.levels:
        report = run_board(federation(level), level, a.out)
        result.append(report)
        print(level, report["estimated_lines_u0interior_u0gateway_u1interior_u1gateway"],
              report["held_gateway_dipole_line_predicted"],
              report["held_mean_total_variation_over_times_axis_banks"], flush=True)
    (a.out / "native_spectroscopy.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
