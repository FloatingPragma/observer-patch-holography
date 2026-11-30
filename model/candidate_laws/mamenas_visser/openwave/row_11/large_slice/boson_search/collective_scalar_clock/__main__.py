"""Compare the observer scalar with a separate clock controlled by two native turns."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import photon_routes_replay as route
from ..scalar_material_probe.__main__ import enrolled_pairs, replay
from ..vertex_or_transient.__main__ import verify


HERE = Path(__file__).resolve().parent
TOL = 2e-12


def standard_axes():
    singlet = np.eye(3).ravel() / np.sqrt(3)
    vector = np.zeros((3, 3))
    vector[0, 1] = 1 / np.sqrt(2)
    vector[1, 0] = -vector[0, 1]
    tensor = np.diag([1, -1, 0]).ravel() / np.sqrt(2)
    return np.stack((singlet, vector.ravel(), tensor))


def ensemble(design):
    """Create the paired material turn arms and calibrate on separate stocks."""
    standards = standard_axes()
    unit = np.eye(9)
    exchange = np.moveaxis(unit.reshape(3, 3, 9), 0, 1).reshape(9, 9)
    trace_line = np.outer(standards[0], standards[0])
    vector = (unit - exchange) / 2
    tensor = unit - trace_line - vector
    projectors = np.stack((trace_line, vector, tensor))
    edges = [(a, b) for p, q in route.law.LABELLING for a, b in ((p, q), (q, p))]
    assert len(edges) == 60
    turn = np.stack(
        [route.rotation_bank(*edge)[design["posts_minus_count"], 1] for edge in edges]
    )
    np.testing.assert_allclose(
        turn @ turn.transpose(0, 2, 1), np.broadcast_to(np.eye(3), turn.shape), atol=TOL
    )
    np.testing.assert_allclose(np.linalg.det(turn), 1, atol=TOL)

    paired, one_port = [], []
    for repetition in design["repetitions"]:
        powers = np.linalg.matrix_power(turn, repetition)
        paired.append(np.mean([np.kron(r, r) for r in powers], axis=0))
        one_port.append(np.kron(np.eye(3), powers.mean(axis=0)))
    paired = np.stack(paired)
    contrasts = np.einsum("ri,nij,rj->rn", standards, paired, standards)
    np.testing.assert_allclose(
        paired, np.einsum("rn,rij->nij", contrasts, projectors), atol=TOL, rtol=0
    )
    weights = np.linalg.solve(contrasts, [1, 0, 0])
    assert np.all(weights > 0)
    np.testing.assert_allclose(weights.sum(), 1, atol=TOL, rtol=0)
    coupled = np.einsum("n,nij->ij", weights, paired)
    residual = np.max(abs(coupled - trace_line))
    np.testing.assert_allclose(coupled, trace_line, atol=TOL, rtol=0)
    local = np.einsum("n,nij->ij", weights, np.asarray(one_port))
    np.testing.assert_allclose(local, np.trace(local) / 9 * unit, atol=TOL, rtol=0)
    return coupled, local, exchange, contrasts, weights, residual


def read_clock(turn, preparation):
    return (1 + np.einsum("...i,ij,...j->...", preparation, turn, preparation)) / 2


def observer_read(coupled, local):
    def read(native, appointments, stocks, _turn, _calibration):
        left, right = np.moveaxis(stocks, -2, 0)
        pairs = np.einsum("...i,...j->...ij", left, right).reshape(*native.shape, 9)
        clock = read_clock(coupled, pairs)
        one_port = read_clock(local, pairs)
        np.testing.assert_allclose(clock, (2 - native) / 3, atol=TOL, rtol=0)
        np.testing.assert_allclose(one_port, one_port[0, 0], atol=TOL, rtol=0)

        # Rotate the actual held pairs together by a separately fixed cyclic
        # chart relabeling. A calibrated common scalar response must survive.
        rotate = np.roll(np.eye(3), 1, axis=0)
        np.testing.assert_allclose(
            read_clock(coupled, pairs @ np.kron(rotate, rotate).T),
            clock,
            atol=TOL,
            rtol=0,
        )
        return np.stack((native, clock, one_port), axis=-1), {
            "first_original_appointment": appointments[0].tolist(),
            "first_original_clock_plus": round(float(clock[0, 0]), 12),
        }

    return read


def simulate(design, controls, results):
    shots = design["shots_per_lab_arm"]
    family = sum(p.size for _, p in results) * len(design["count_seeds"])
    family += controls.size * len(design["calibration_seeds"])
    radius = np.sqrt(np.log(2 * family / 0.01) / (2 * shots))
    calibration = np.stack(
        [
            np.random.default_rng(seed).binomial(shots, controls.clip(0, 1))
            for seed in design["calibration_seeds"]
        ]
    )
    np.testing.assert_array_less(abs(calibration / shots - controls), radius)
    samplers = [np.random.default_rng(seed) for seed in design["count_seeds"]]
    for header, p in results:
        counts = np.stack(
            [sampler.binomial(shots, p.clip(0, 1)) for sampler in samplers]
        )
        np.testing.assert_array_less(abs(counts / shots - p), radius)
        difference = (counts[:, :, 1] - counts[:, :, 0]) / shots
        resolution = np.where(abs(difference) > 2 * radius, np.sign(difference), 0)
        agreed = (resolution[0] != 0) & (resolution[0] == resolution[1])
        joined = agreed[:, 0] & agreed[:, 1]
        assert np.all(resolution[0, joined, 0] == -resolution[0, joined, 1])
        assert not agreed[:, 2].any()
        header["clock_control"] = header.pop("co_rotated_preparation")
        header.pop("material_clock_minus_reference_axial_and_transverse")
        header.update(
            {
                "independent_detected_differences": agreed.sum(axis=0).tolist(),
                "independent_joined_opposite_difference_signs": int(joined.sum()),
                "largest_exact_arm_clock_difference": round(
                    float(np.max(abs(p[:, 1, 1] - p[:, 0, 1]))), 12
                ),
                "counts_by_lab_appointment_arm_and_meter": counts.tolist(),
            }
        )
    return radius, calibration


def run(design):
    coupled, local, exchange, contrasts, weights, residual = ensemble(design)
    references = standard_axes()
    ordinary_swap_minus = 1 - read_clock(exchange, references)
    clock, local_clock = (read_clock(turn, references) for turn in (coupled, local))
    np.testing.assert_allclose(ordinary_swap_minus, [0, 1, 0], atol=TOL, rtol=0)
    np.testing.assert_allclose(clock, [1, 0.5, 0.5], atol=TOL, rtol=0)
    controls = np.column_stack((ordinary_swap_minus, clock, local_clock))
    raw = (HERE / design["replay"]).read_bytes()
    replay_design = json.loads(raw)
    observer = observer_read(coupled, local)
    results = [replay(pair, replay_design, read=observer) for pair in enrolled_pairs()]
    radius, calibration = simulate(design, controls, results)
    return {
        "replay_design_sha256": sha256(raw).hexdigest(),
        "clock_station_seeds": design["count_seeds"],
        "calibration_seed_pair": design["calibration_seeds"],
        "shots_per_lab_arm": design["shots_per_lab_arm"],
        "simultaneous_99_arm_difference_half_width": round(float(2 * radius), 12),
        "material_contrasts_by_spin_and_repetition": contrasts.round(12).tolist(),
        "choice_weights_by_repetition": weights.round(12).tolist(),
        "trace_projector_maximum_matrix_residual": float(residual),
        "meter_order": [
            "native_swap_minus",
            "collective_clock_plus",
            "one_port_clock_plus",
        ],
        "control_order": ["trace_scalar", "antisymmetric", "traceless_symmetric"],
        "control_detector_probabilities": controls.round(12).tolist(),
        "calibration_counts_by_lab_preparation_meter": calibration.tolist(),
        "paired_gateways": [row for row, _ in results],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    design = (HERE / "design.json").read_bytes()
    result = {"design_sha256": sha256(design).hexdigest(), **run(json.loads(design))}
    receipt = HERE / "receipt.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(receipt.read_bytes()), result)
    for row in result["paired_gateways"]:
        print(
            row["source_and_receiver"],
            len(row["same_clock_dates"]),
            row["independent_detected_differences"],
        )


if __name__ == "__main__":
    main()
