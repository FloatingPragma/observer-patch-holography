"""Compare the gauge paper's projective spin lift with signed circular readings at the enrolled release."""

import json
from math import cos, log, pi, sin, sqrt

import numpy as np

from . import spectator_work_meter as work

lab = work.lab
RESULT = lab.HERE / "spectator-spin-lift.json"
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)
ANGULAR = np.array([1j * lab.law.hat(v) for v in np.eye(3)])
SHOTS = 2**18


def decoded(u):
    circular = np.array([np.vdot(u, J @ u).real for J in ANGULAR])
    return (np.eye(2) + sum(p * q for p, q in zip(circular, PAULI, strict=True))) / 2


def lifted(r):
    angle = np.arccos(np.clip((np.trace(r) - 1) / 2, -1, 1))
    if angle < 1e-7:
        np.testing.assert_allclose(r, np.eye(3), atol=1e-13)
        return np.eye(2, dtype=complex)
    skew = (r - r.T) / (2 * sin(angle))
    axis = np.array([skew[2, 1], skew[0, 2], skew[1, 0]])
    np.testing.assert_allclose(axis @ axis, 1, atol=4e-13)
    return cos(angle / 2) * np.eye(2) - 1j * sin(angle / 2) * sum(
        a * p for a, p in zip(axis, PAULI, strict=True)
    )


def run():
    owners, words, stocks, digest = work.enrolled()
    basis, g = work.rung_basis()
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    first_count = bytes.fromhex(capture["sign1"])[31].bit_count()
    projectors = []
    for spin in ANGULAR:
        eigen, b = np.linalg.eigh(spin)
        np.testing.assert_allclose(eigen, [-1, 0, 1], atol=1e-13)
        projectors.append(b)
    readings, maximum_error = {}, 0.0
    for label, donor in (("upper", 2), ("lower", 0)):
        prep = work.prepare(stocks, basis, donor)
        out, banks = lab.second_internal(lab.turn_gateway(prep, first_count), words, owners)
        responses = []
        for i, p in work.TARGETS:
            # Reconstruct SU(2) transport from the same posted native turns, using
            # only their real rotations and the continuous half-angle convention.
            U = np.eye(2, dtype=complex)
            if p == lab.PORTS[i]:
                U = lifted(lab.sim.rotation(*lab.PORTS, first_count)[3:, 3:].real)
            for j in reversed(range(30)):
                a, b = lab.law.LABELLING[j]
                if p in (a, b):
                    n = int(banks[i, j]).bit_count()
                    U = lifted(lab.sim.rotation(a, b, n)[3:, 3:].real) @ U
            candidate = U @ decoded(prep[i, p]) @ U.conj().T
            np.testing.assert_allclose(candidate, decoded(out[i, p]), atol=2e-13)
            np.testing.assert_allclose(np.linalg.eigvalsh(candidate), [0, 1], atol=3e-13)
            np.testing.assert_allclose((-U) @ decoded(prep[i, p]) @ (-U).conj().T, candidate, atol=0)
            rates = [(1 + np.trace(candidate @ s).real) / 2 for s in PAULI]
            stations = []
            for seed in (640213, 640245):
                rng = np.random.default_rng(np.random.SeedSequence([seed, donor, i, p]))
                counts = []
                for analyzer in projectors:
                    port_probs = abs(analyzer.conj().T @ out[i, p]) ** 2
                    minus, zero, plus = rng.multinomial(SHOTS, port_probs / port_probs.sum())
                    # The fair split of the zero rung implements (I+J_a)/2.
                    counts.append(int(plus + rng.binomial(zero, 0.5)))
                maximum_error = max(maximum_error, max(abs(np.array(counts) / SHOTS - rates)))
                stations.append(counts)
            responses.append(
                {
                    "target": [lab.ROWS[i], p],
                    "predicted_qubit_up_rates": np.round(rates, 9).tolist(),
                    "qubit_up_counts_by_station": stations,
                }
            )
        readings[label] = responses
    margin = sqrt(log(2 * 36 / 0.01) / (2 * SHOTS))
    assert maximum_error < margin
    # Signed two-arm experiment on the enrolled one-negative phase ruler. The
    # route is a controlled replay; the original archive contains no such loop.
    repeats = round(2 * pi / g)
    R = lab.sim.rotation(*lab.PORTS, 1)[3:, 3:].real
    V = lifted(R)
    rho = decoded(basis[:, 2])
    material = (1 + np.vdot(basis[:, 2], np.linalg.matrix_power(R, repeats) @ basis[:, 2]).real) / 2
    spinor = (1 + np.trace(rho @ np.linalg.matrix_power(V, repeats)).real) / 2
    assert material > 0.99 and spinor < 0.01
    counts = []
    for seed in (640251, 640253):
        rng = np.random.default_rng(seed)
        counts.append([int(rng.binomial(SHOTS, material)), int(rng.binomial(SHOTS, spinor))])
    loop_margin = sqrt(log(2 * 4 / 0.01) / (2 * SHOTS))
    assert np.max(abs(np.array(counts) / SHOTS - [material, spinor])) < loop_margin
    for i, p in work.TARGETS:
        np.testing.assert_allclose(decoded(stocks[i, p]), np.eye(2) / 2, atol=1e-13)
    return {
        "capture_sha256": digest,
        "enrolled_sign_byte": int(bytes.fromhex(capture["sign1"])[31]),
        "fixed_first_count": first_count,
        "shots_per_station_setting": SHOTS,
        "signed_circular_readers": readings,
        "largest_frequency_error": round(float(maximum_error), 9),
        "simultaneous_99_margin": round(margin, 9),
        "near_full_turn": {
            "turns": repeats,
            "angle_rad": round(float(g * repeats), 10),
            "ordinary_triplet_reference_bright": round(float(material), 9),
            "supplied_spinor_reference_bright": round(float(spinor), 9),
            "station_triplet_then_spinor_counts": counts,
            "simultaneous_99_margin": round(loop_margin, 9),
        },
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Spectator spin-lift experiment differs from the deposit")
    print(json.dumps(result, indent=2, allow_nan=False))
