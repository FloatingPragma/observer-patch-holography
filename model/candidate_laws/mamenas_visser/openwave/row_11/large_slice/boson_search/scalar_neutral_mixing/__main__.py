"""Test whether a measured rotational scalar supplies neutral electroweak mixing."""

import argparse
from hashlib import sha256
import json
from math import atan2, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .. import photon_routes_replay as route
from ..collective_scalar_clock.__main__ import ensemble, read_clock
from ..scalar_material_probe.__main__ import enrolled_pairs, replay
from ..vertex_or_transient.__main__ import verify
from .....row_22.lean_10m_evidence.colour_bracket import port_generators, recorded_owners


HERE = Path(__file__).resolve().parent
TOL = 2e-12
IDENTITY = np.eye(3)


def axial_vector(rotation):
    skew = (rotation - rotation.T) / 2
    return np.array([skew[2, 1], skew[0, 2], skew[1, 0]])


def clock_frame(turn, archived_axes):
    sine_axis = axial_vector(turn)
    sine = np.linalg.norm(sine_axis)
    angle = atan2(sine, (np.trace(turn) - 1) / 2)
    third = sine_axis / sine
    first = next(axis for axis in archived_axes if np.linalg.norm(np.cross(third, axis)) > TOL)
    first = first - (first @ third) * third
    first /= np.linalg.norm(first)
    second = np.cross(third, first)
    j = np.array([1j * route.law.hat(axis) for axis in (first, second, third)])
    np.testing.assert_allclose(j[0] @ j[1] - j[1] @ j[0], 1j * j[2], atol=TOL, rtol=0)
    np.testing.assert_allclose(np.linalg.eigvalsh(j), [[-1, 0, 1]] * 3, atol=TOL, rtol=0)
    np.testing.assert_allclose(expm(-1j * angle * j[2]), turn, atol=TOL, rtol=0)
    return angle, j


def response_form(preparation, generators):
    """Norm coefficients of the generator tangent on the calibrated preparation."""
    responses = np.einsum("kij,...j->...ki", generators, preparation)
    return np.einsum("...ki,...li->...kl", responses.conj(), responses).real


def ramsey_plus(overlap):
    return (1 + overlap.real) / 2


def mark_phase_reference(angle):
    mark = np.diag([0., 1.])
    mean_mark = (np.kron(mark, np.eye(2)) + np.kron(np.eye(2), mark)) / 2
    generator = mean_mark / 2
    pulse = expm(-1j * angle * generator)
    return ramsey_plus(pulse.diagonal()[[0, 3]]).tolist()


def doublet_control(angle):
    # The independent supplied representation uses the declared equal-coupling
    # convention. The phase sign follows the weak generator convention below.
    su2 = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    y = np.eye(2)
    generators = np.stack((*su2, y)) / 2
    vacuum = np.array([0, 1], dtype=complex)
    form = response_form(vacuum, generators)
    predicted = np.eye(4) / 4
    predicted[2, 3] = predicted[3, 2] = -1 / 4
    np.testing.assert_allclose(form, predicted, atol=TOL, rtol=0)
    probabilities = [
        ramsey_plus(np.vdot(vacuum, expm(-1j * angle * (generators[2] + sign * generators[3])) @ vacuum))
        for sign in (1, -1)
    ]
    np.testing.assert_allclose(probabilities, [1, (1 + np.cos(angle)) / 2], atol=TOL, rtol=0)
    return form, np.asarray(probabilities)


def probe(coupled, archived_axes):
    def read(native, appointments, stocks, turn, _calibration):
        angle, weak = clock_frame(turn, archived_axes)
        control_form, control_p = doublet_control(angle)
        left, right = np.moveaxis(stocks, -2, 0)
        pairs = np.einsum("...i,...j->...ij", left, right).reshape(*native.shape, 9)
        clock = read_clock(coupled, pairs)
        trace_weight = 2 * clock - 1
        np.testing.assert_allclose(trace_weight, (1 - 2 * native) / 3, atol=TOL, rtol=0)
        generators = np.stack([np.kron(j, IDENTITY) + np.kron(IDENTITY, j) for j in weak] + [np.eye(9) / 2])
        form = response_form(pairs, generators)
        np.testing.assert_allclose(form[..., 2, 3], 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(form[..., 3, :3], 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(form[..., 3, 3], 1 / 4, atol=TOL, rtol=0)
        np.testing.assert_allclose(np.trace(form[..., :3, :3], axis1=-2, axis2=-1), 4, atol=TOL, rtol=0)
        weak_spectrum = np.linalg.eigvalsh(form[..., :3, :3])
        overlap = abs(np.einsum("...i,...i->...", left, right))
        np.testing.assert_allclose(
            weak_spectrum[..., :2], np.stack((1 - overlap, 1 + overlap), axis=-1), atol=TOL, rtol=0
        )
        np.testing.assert_allclose(weak_spectrum[..., 2], 2, atol=TOL, rtol=0)

        paired_turn = np.kron(turn, turn)
        same_or_reversed = [
            ramsey_plus(np.einsum("...i,ij,...j->...", pairs, np.exp(-1j * sign * angle / 2) * paired_turn, pairs))
            for sign in (1, -1)
        ]
        np.testing.assert_allclose(same_or_reversed[0], same_or_reversed[1], atol=TOL, rtol=0)
        max_equal = (1 + np.cos(angle / 2)) / 2
        assert same_or_reversed[0].max() <= max_equal + TOL

        # Applying the central-only phase to an orthogonal-sector blank
        # leaves its independent calibrated path reading at one.
        charge_controls = mark_phase_reference(angle)
        probabilities = np.stack((clock, *same_or_reversed), axis=-1)
        metadata = {
            "first_matched_appointment": appointments[0].tolist(),
            "weak_turn_angle_rad": round(angle, 12),
            "clock_electroweak_reference_equal_and_reversed": control_p.round(12).tolist(),
            "clock_electroweak_reference_form": control_form.round(12).tolist(),
            "central_phase_blank_and_marked": charge_controls,
            "mixed_weak_central_tangent_max": float(np.max(abs(form[..., :3, 3]))),
            "maximum_equal_sign_clock": float(same_or_reversed[0].max()),
            "equal_sign_clock_upper_bound": float(max_equal),
            "maximum_observed_trace_clock_contrast": float(np.max(abs(clock[:, 0] - clock[:, 1]))),
            "minimum_weak_tangent_eigenvalue": float(weak_spectrum.min()),
            "maximum_weak_tangent_eigenvalue": float(weak_spectrum.max()),
            "trace_weak_tangent_response": 4.,
        }
        return probabilities, metadata

    return read


def write_labs(design, rows):
    shots = design["shots_per_bank"]
    family = sum(p.size + 4 for _, p in rows) * len(design["lab_seeds"])
    radius = sqrt(log(2 * family / .01) / (2 * shots))
    labs = [np.random.default_rng(seed) for seed in design["lab_seeds"]]
    for result, p in rows:
        keys = result.pop("co_rotated_preparation")
        result.pop("material_clock_minus_reference_axial_and_transverse")
        result.update(keys)
        control = np.array(keys["clock_electroweak_reference_equal_and_reversed"] + keys["central_phase_blank_and_marked"])
        c = np.array([lab.binomial(shots, control.clip(0, 1)) for lab in labs])
        counts = np.array([lab.binomial(shots, p.clip(0, 1)) for lab in labs])
        np.testing.assert_array_less(abs(c / shots - control), radius)
        np.testing.assert_array_less(abs(counts / shots - p), radius)
        split = (counts[..., 1] - counts[..., 2]) / shots
        scalar = (counts[:, :, 1, 0] - counts[:, :, 0, 0]) / shots
        detected = np.all(abs(scalar) > 2 * radius, axis=0) & (np.sign(scalar[0]) == np.sign(scalar[1]))
        assert not np.any(abs(split) > 2 * radius)
        assert np.all((c[:, 0] - c[:, 1]) / shots > 2 * radius)
        result.update(
            {"same_source_neutral_arm_split_resolved": 0, "trace_clock_contrasts_resolved": int(detected.sum()),
             "calibration_counts_by_lab": c.tolist(), "clock_counts_sha256": sha256(counts.astype(">i8").tobytes()).hexdigest()}
        )
    return radius


def run(design):
    _, turns = port_generators(recorded_owners()[0])
    axes = [axial_vector(turn) for turn in turns]
    clock_bytes = (HERE / design["collective_trace_clock"]).read_bytes()
    coupled, *_ = ensemble(json.loads(clock_bytes))
    raw = (HERE / design["matched_appointments"]).read_bytes()
    read = probe(coupled, axes)
    records = [replay(pair, json.loads(raw), read=read) for pair in enrolled_pairs()]
    radius = write_labs(design, records)
    return {"source_replay_design_sha256": sha256(raw).hexdigest(),
            "trace_clock_design_sha256": sha256(clock_bytes).hexdigest(),
            "simultaneous_99_difference_half_width": 2 * radius, "shots_per_bank": design["shots_per_bank"],
            "count_lab_seeds": design["lab_seeds"], "gateways": [row for row, _ in records]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (HERE / "design.json").read_bytes()
    record = {"design_sha256": sha256(raw).hexdigest(), **run(json.loads(raw))}
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(path.read_bytes()), record)
    for row in record["gateways"]:
        print(row["source_and_receiver"], len(row["same_clock_dates"]), row["trace_clock_contrasts_resolved"],
              row["same_source_neutral_arm_split_resolved"], row["minimum_weak_tangent_eigenvalue"])


if __name__ == "__main__":
    main()
