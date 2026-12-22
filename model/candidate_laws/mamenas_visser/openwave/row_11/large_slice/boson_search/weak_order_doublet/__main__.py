"""Compare two whole pair turns in opposite orders on matched receiver clocks."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..collective_scalar_clock.__main__ import ensemble, read_clock
from ..scalar_material_probe.__main__ import enrolled_pairs, replay
from ..scalar_neutral_mixing.__main__ import axial_vector, clock_frame, doublet_control
from ..vertex_or_transient.__main__ import verify
from .....row_22.lean_10m_evidence.colour_bracket import port_generators, recorded_owners


HERE = Path(__file__).resolve().parent
TOL = 2e-12


def half_turn(generator):
    return expm(-1j * np.pi * generator)


def orders(turns):
    a, b = turns
    return a @ b, b @ a


def dark_probability(first, second, offered):
    diff = np.einsum("ij,...j->...i", (first - second) / 2, offered)
    return (abs(diff)**2).sum(axis=-1)


def pair_turn(turn):
    return np.kron(turn, turn)


def probe(collective, archived_axes):
    def read(native, appointments, stocks, turn, _calibration):
        angle, generators = clock_frame(turn, archived_axes)
        # The axes are fixed from the observed signed turns before the switch.
        x, y = generators[:2]
        first, second = orders([pair_turn(half_turn(d)) for d in (x, y)])
        np.testing.assert_allclose(first, second, atol=TOL, rtol=0)
        real_left, real_right = np.moveaxis(stocks, -2, 0)
        offered = np.einsum("...i,...j->...ij", real_left, real_right).reshape(*native.shape, 9)
        np.testing.assert_allclose(np.linalg.norm(offered, axis=-1), 1, atol=TOL, rtol=0)
        scalar = read_clock(collective, offered)
        np.testing.assert_allclose(2 * scalar - 1, (1 - 2 * native) / 3, atol=TOL, rtol=0)

        dark_pair = dark_probability(first, second, offered)
        np.testing.assert_allclose(dark_pair, 0, atol=TOL, rtol=0)
        first_tilt, second_tilt = orders([pair_turn(half_turn(d)) for d in (x, (x+y)/sqrt(2))])
        tilted = dark_probability(first_tilt, second_tilt, offered)
        assert tilted.max() > .05

        pauli_x = np.array([[0, 1], [1, 0]])
        pauli_y = np.array([[0, -1j], [1j, 0]])
        first_spin, second_spin = orders([half_turn(d / 2) for d in (pauli_x, pauli_y)])
        np.testing.assert_allclose(first_spin, -second_spin, atol=TOL, rtol=0)
        np.testing.assert_allclose(dark_probability(first_spin, second_spin, np.eye(2)),
                                   [1., 1.], atol=TOL, rtol=0)
        singlet = float(dark_probability(np.eye(1), np.eye(1), np.ones(1)))
        spinor = np.broadcast_to(np.array([1.]), native.shape)
        tensor_singlet = np.broadcast_to(singlet, native.shape)
        form, separate_mix = doublet_control(angle)
        return np.stack((scalar, dark_pair, tilted, spinor, tensor_singlet), axis=-1), {
            "first_matched_appointment": appointments[0].tolist(),
            "calibrated_native_angle_rad": round(angle, 12),
            "pair_order_operator_norm_difference": round(float(np.linalg.norm(first-second, 2)), 12),
            "spinor_order_operator_norm_difference": round(float(np.linalg.norm(first_spin-second_spin, 2)), 12),
            "spinor_neutral_tangent_form": np.round(form, 12).tolist(),
            "separate_spinor_equal_and_reversed_neutral_clock": np.round(separate_mix, 12).tolist(),
        }

    return read


def counts(design, results):
    n = design["starts_per_bank"]
    seeds = design["count_seeds"]
    family = sum(p.size for row, p in results) * len(seeds)
    margin = sqrt(log(2 * family / .01) / (2 * n))
    stations = [np.random.default_rng(seed) for seed in seeds]
    reports = []
    for receipt, p in results:
        calibrations = receipt.pop("co_rotated_preparation")
        receipt.pop("material_clock_minus_reference_axial_and_transverse")
        p = p.round(12).clip(0, 1)
        reads = np.asarray([station.binomial(n, p) for station in stations])
        np.testing.assert_array_less(abs(reads/n-p), margin)
        assert np.count_nonzero(reads[..., 1]) == np.count_nonzero(reads[..., 4]) == 0
        assert np.all(reads[..., 3] == n)
        scalar_difference = (reads[:, :, 1, 0] - reads[:, :, 0, 0]) / n
        scalar_resolved = np.all(abs(scalar_difference) > 2 * margin, axis=0)
        scalar_resolved &= np.sign(scalar_difference[0]) == np.sign(scalar_difference[1])
        tilted_resolved = np.all(reads[..., 2] / n > margin, axis=0)
        assert tilted_resolved.sum() > 0
        assert scalar_resolved.sum() > 0
        receipt.update(calibrations)
        receipt.update({
            "states_in_two_preparation_arms": p.shape[0] * p.shape[1],
            "held_collective_scalar_changes_resolved_by_both_labs": int(scalar_resolved.sum()),
            "tilt_dark_resolved_by_both_labs": int(tilted_resolved.sum()),
            "max_ordinary_tilt_dark_probability": float(p[..., 2].max()),
            "dark_counts_by_station_meter": reads.sum(axis=(1, 2)).tolist(),
            "all_observer_counts_sha256": sha256(reads.astype(">i8").tobytes()).hexdigest(),
        })
        reports.append(receipt)
    return {"starts_per_bank": n, "station_seeds": seeds, "simultaneous_99_probability_margin": margin,
            "count_axis_order": ["scalar_bright", *design["groups"]], "gateways": reports}


def run(design):
    clock = (HERE / design["trace_clock"]).read_bytes()
    matched = (HERE / design["matched_appointments"]).read_bytes()
    coupled, *_ = ensemble(json.loads(clock))
    _, turns = port_generators(recorded_owners()[0])
    read = probe(coupled, [axial_vector(turn) for turn in turns])
    results = [replay(pair, json.loads(matched), read=read) for pair in enrolled_pairs()]
    return {"clock_design_sha256": sha256(clock).hexdigest(),
            "matched_appointments_sha256": sha256(matched).hexdigest(), **counts(design, results)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    raw = (HERE / "design.json").read_bytes()
    results = {"design_sha256": sha256(raw).hexdigest(), **run(json.loads(raw))}
    receipt = HERE / "receipt.json"
    if options.write:
        receipt.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(receipt.read_bytes()), results)
    for row in results["gateways"]:
        print(row["source_and_receiver"], row["states_in_two_preparation_arms"],
              row["held_collective_scalar_changes_resolved_by_both_labs"],
              row["tilt_dark_resolved_by_both_labs"], row["dark_counts_by_station_meter"])


if __name__ == "__main__":
    main()
