"""Compare native terminal marker records after matched one-cell releases."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from model.candidate_laws.interval_echo import candidate as ie
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier


HERE = Path(__file__).resolve().parent
STOPS = (1, 2, 4, 8)
SEEDS = (20261130211, 20261130229)
SHOTS = 2**20
TOL = 3e-13
ARMS = ("localized", "phase_plus", "phase_minus", "copied_plus", "copied_minus")


def native_marker_kernel(board):
    """Verify the pooled terminal-read algebra on the whole endpoint space."""
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)
    sectors = [np.kron(a, b) for a in mv.SECTORS for b in mv.SECTORS]
    transfers = []
    worst = 0.0
    for seam in board.seams:
        effects = np.zeros((4, 36, 36), complex)
        for sign, contrast in ((1, 0.0), (-1, math.sqrt(2))):
            comparison = (eye + sign * swap) / 2
            native = mv.seam_kraus(seam, contrast)
            for i, pair in enumerate(mv.pair_kraus(native)):
                edge_operator = pair @ comparison
                effects[i] += edge_operator.conj().T @ edge_operator
        for got, f in zip(effects, sectors, strict=True):
            want = (f + swap @ f @ swap) / 2
            worst = max(worst, float(np.max(abs(got - want))))
        exchange = np.eye(board.n)
        a, b = seam
        exchange[[a, b]] = exchange[[b, a]]
        transfers.append(exchange)
    if worst > TOL:
        raise ArithmeticError(
            "Native endpoint effects do not give the pooled marker law"
        )
    kernel = (np.eye(board.n) + np.mean(transfers, axis=0)) / 2
    np.testing.assert_allclose(
        kernel, np.eye(board.n) - board.laplacian().toarray() / 60, atol=TOL, rtol=0
    )
    return kernel, worst


def probabilities(board, kernel):
    hamiltonian = ie.response(board)
    centered = hamiltonian - hamiltonian[0, 0] * np.eye(board.n)
    laplacian = board.laplacian().toarray()
    np.testing.assert_array_equal(
        hamiltonian, 6 * ie.KAPPA * np.eye(board.n) + laplacian / 2
    )
    eigen, basis = np.linalg.eigh(centered)
    first_bracket = math.pi / (eigen[-1] - eigen[0])
    a, b = np.eye(board.n)[[0, 1]]
    coherent = [(a + 1j * b) / math.sqrt(2), (a - 1j * b) / math.sqrt(2)]
    analyzer = np.abs(np.asarray(coherent).conj() @ np.asarray(coherent).T) ** 2
    np.testing.assert_allclose(analyzer, np.eye(2), atol=TOL, rtol=0)
    home_weights = basis[0] ** 2
    overlap = np.array([(basis.T @ state) for state in coherent])
    records = []
    for count in STOPS:
        marker = np.linalg.matrix_power(kernel, count)
        home = marker[0, 0]

        def residual(time):
            return abs(np.exp(-1j * time * eigen) @ home_weights) ** 2 - home

        time = brentq(residual, 0.0, first_bracket, xtol=1e-14)
        propagator = expm(-1j * time * centered)
        np.testing.assert_allclose(abs(propagator[0, 0]) ** 2, home, atol=TOL, rtol=0)
        wave = (basis @ (np.exp(-1j * time * eigen) * overlap).T).T
        np.testing.assert_allclose(
            wave, (propagator @ np.asarray(coherent).T).T, atol=TOL, rtol=0
        )
        interval_phases = abs(wave) ** 2
        interval_copy = (
            (abs(propagator[:, 0]) ** 2) + (abs(propagator[:, 1]) ** 2)
        ) / 2
        interval_exact = np.vstack(
            (abs(propagator[:, 0]) ** 2, interval_phases, interval_copy, interval_copy)
        )
        effect = 2 * np.imag(propagator[:, 0] * propagator[:, 1].conj())
        np.testing.assert_allclose(
            interval_phases[0] - interval_phases[1], effect, atol=TOL, rtol=0
        )
        visser_occupied = (marker[:, 0] + marker[:, 1]) / 2
        visser_exact = np.vstack(
            (marker[:, 0], np.repeat(visser_occupied[None, :], 4, axis=0))
        )
        records.append((count, time, home, interval_exact, visser_exact))
    return first_bracket, analyzer, records


def bank(rng, exact, error):
    exact = np.asarray(exact)
    np.testing.assert_allclose(exact.sum(axis=1), 1, atol=TOL, rtol=0)
    counts = np.array([rng.multinomial(SHOTS, row / row.sum()) for row in exact])
    np.testing.assert_array_equal(counts.sum(axis=1), np.full(len(exact), SHOTS))
    if np.max(abs(counts / SHOTS - exact)) > error + TOL:
        raise ArithmeticError(
            "Simulated bank fell outside the simultaneous error allowance"
        )
    return counts


def read_contrast(counts, error):
    difference = (counts[1, 1] - counts[2, 1]) / SHOTS
    interval = [difference - 2 * error, difference + 2 * error]
    copied_difference = (counts[3, 1] - counts[4, 1]) / SHOTS
    if abs(copied_difference) > 2 * error:
        raise ArithmeticError("Copied source showed a resolved phase contrast")
    return {
        "terminal_counts": counts.tolist(),
        "phase_difference_at_1": difference,
        "simultaneous_99_interval": interval,
        "copied_difference_at_1": copied_difference,
    }


def run():
    board = carrier.cell()
    kernel, error_dual = native_marker_kernel(board)
    end, analyzer, inputs = probabilities(board, kernel)
    bins = len(SEEDS) * (4 + len(STOPS) * 2 * len(ARMS) * board.n)
    error = math.sqrt(math.log(2 * bins / 0.01) / (2 * SHOTS))
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    launch_read = [bank(rng, analyzer, error).tolist() for rng in labs]
    stops = []
    for count, time, home, interval_exact, visser_exact in inputs:
        by_law = {}
        for law, exact in (
            ("interval_echo", interval_exact),
            ("mamenas_visser", visser_exact),
        ):
            stations = [read_contrast(bank(rng, exact, error), error) for rng in labs]
            by_law[law] = {
                "exact_port_probabilities": exact.tolist(),
                "exact_phase_difference_at_1": float(exact[1, 1] - exact[2, 1]),
                "exact_phase_total_variation": float(
                    abs(exact[1] - exact[2]).sum() / 2
                ),
                "stations": stations,
            }
        for i, mv_bank in enumerate(by_law["mamenas_visser"]["stations"]):
            lo, hi = mv_bank["simultaneous_99_interval"]
            if lo > 0 or hi < 0:
                raise ArithmeticError(
                    "Mamenas–Visser showed a resolved terminal phase contrast"
                )
            first = by_law["interval_echo"]["stations"][i]
            if first["simultaneous_99_interval"][0] <= hi:
                raise ArithmeticError(
                    "The observed phase response did not separate the candidates"
                )
            if (
                abs(first["terminal_counts"][0][0] - mv_bank["terminal_counts"][0][0])
                / SHOTS
                > 2 * error
            ):
                raise ArithmeticError("Localized-return calibration banks differ")
        stops.append(
            {
                "mamenas_visser_offers": count,
                "interval_echo_exchange_time": time,
                "matched_localized_home_probability": home,
                "laws": by_law,
            }
        )
    sources = (
        HERE / "PROTOCOL.md",
        Path(mv.__file__),
        Path(ie.__file__),
        Path(ie.contrast.__file__),
        Path(ie.native_law.__file__),
        Path(carrier.__file__),
    )
    root = HERE.parents[2]
    return {
        "sha256": {
            str(p.relative_to(root)): sha256(p.read_bytes()).hexdigest()
            for p in sources
        },
        "source_ports": [0, 1],
        "terminal_arms": ARMS,
        "seeds": SEEDS,
        "starts_per_bank": SHOTS,
        "number_of_simultaneous_probabilities": bins,
        "probability_radius_99": error,
        "launch_quadrature_counts": launch_read,
        "mamenas_visser_max_endpoint_dual_residual": error_dual,
        "interval_echo_monotone_bracket_end": end,
        "stops": stops,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "results.json"
    report = run()
    data = json.dumps(report, indent=2) + "\n"
    if args.write:
        with path.open("x") as target:
            target.write(data)
    elif path.read_text() != data:
        raise SystemExit("Matched marker records differ")
    for stop in report["stops"]:
        losses = {
            key: (
                row["exact_phase_difference_at_1"],
                [v["simultaneous_99_interval"] for v in row["stations"]],
            )
            for key, row in stop["laws"].items()
        }
        print(stop["mamenas_visser_offers"], losses)


if __name__ == "__main__":
    main()
