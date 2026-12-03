"""Sealed one-face field/pair work control using a supplied feedback interaction."""

import argparse
from hashlib import sha256
import json
from math import acos, cos, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

# E is the common oriented edge flux in electric units, B is the face value.
# The uncoupled generator exponentiates to the registered exact staggered step.
H = 1 / 3
K = np.array([[6.0, -3 * H], [-3 * H, 1.0]])
J = np.array([[0.0, 1.0], [-1.0, 0.0]])
THETA = acos(1 - 3 * H**2)
DET = 6 - 9 * H**2
RATE = THETA / H
KAPPA = RATE / sqrt(DET)
PAULIX = np.array([[0.0, 1.0], [1.0, 0.0]])


def authenticate(path, receipt_path):
    raw = path.read_bytes()
    receipt = json.loads(receipt_path.read_bytes())
    digest = sha256(raw).hexdigest()
    assert digest == receipt["camera_sha256"]
    nodes = {row[0]: row for row in json.loads(raw)["nodes"]}
    loop = receipt["native_face"]
    for a, b in zip(loop, loop[1:] + loop[:1]):
        slot = nodes[a][4].index(b)
        other = nodes[a][5][slot]
        assert nodes[b][4][other] == a
        assert nodes[b][5][other] == slot
    return {
        "camera_sha256": digest,
        "face": loop,
        "reference_receiver_offset": receipt[
            "offsets_source_partner_receiver_loaded_probe"
        ][2],
    }


def bare_flow(field, duration):
    angle = RATE * duration
    return (cos(angle) * np.eye(2) + sin(angle) * (J @ K) / sqrt(DET)) @ field


def initial(magnetic):
    return np.array([0.0, magnetic, 1.0 + 0.0j, 0.0 + 0.0j])


def reading(y, gap, coupling):
    x = y[:2].real
    psi = y[2:]
    field = float(x @ K @ x / 2)
    pair = float(abs(psi[1]) ** 2)
    overlap = float(np.vdot(psi, PAULIX @ psi).real)
    interaction = float(coupling * x[0] ** 2 * overlap)
    return np.array(
        [
            field,
            pair,
            interaction,
            field + gap * pair + interaction,
            float(np.vdot(psi, psi).real),
        ]
    )


def integrate(gap, coupling, magnetic, feedback=True):
    def equations(_, y):
        e, b = y[:2].real
        psi = y[2:]
        source = 0.0
        if feedback:
            source = 2 * coupling * e * np.vdot(psi, PAULIX @ psi).real
        d_e = KAPPA * (b - 3 * H * e)
        d_b = -KAPPA * (6 * e - 3 * H * b + source)
        d_psi = -1j * (np.diag([0.0, gap]) + coupling * e**2 * PAULIX) @ psi
        return np.array([d_e, d_b, *d_psi])

    def zero_field(_, y):
        return y[0].real

    zero_field.direction = -np.sign(magnetic)
    return solve_ivp(
        equations,
        [0, 7],
        initial(magnetic),
        method="DOP853",
        rtol=5e-13,
        atol=5e-14,
        dense_output=True,
        events=zero_field,
        max_step=0.025,
    )


def split_step(y, dt, gap, coupling):
    # Exact flow of each piece: bare face, pair phase, reciprocal interaction.
    def field(s):
        y[:2] = bare_flow(y[:2].real, s)

    def matter(s):
        y[3] *= np.exp(-1j * gap * s)

    def coupled(s):
        e = y[0].real
        theta = coupling * e**2 * s
        overlap = np.vdot(y[2:], PAULIX @ y[2:]).real
        y[2:] = cos(theta) * y[2:] - 1j * sin(theta) * (PAULIX @ y[2:])
        y[1] -= 2 * KAPPA * s * coupling * e * overlap

    field(dt / 2)
    matter(dt / 2)
    coupled(dt)
    matter(dt / 2)
    field(dt / 2)


def compare_split(dense, gap, coupling, magnetic, dt):
    y = initial(magnetic)
    energy = reading(y, gap, coupling)[3]
    h1 = 1 / (2 - 2 ** (1 / 3))
    coefficients = (h1, 1 - 2 * h1, h1)
    worst = worst_energy = 0.0
    for i in range(round(7 / dt)):
        for factor in coefficients:
            split_step(y, dt * factor, gap, coupling)
        t = (i + 1) * dt
        obs = reading(y, gap, coupling)
        worst = max(
            worst, float(np.max(np.abs(obs - reading(dense(t), gap, coupling))))
        )
        worst_energy = max(worst_energy, abs(float(obs[3]) - energy))
    return worst, worst_energy


def terminal_banks(solution, gap, coupling):
    """Use only field pointers, occupancy counts and independent X counts."""
    shots = 2**19
    rng = np.random.default_rng(20261203 + int(100 * gap))
    error = sqrt(log(2 * 8 / 0.01) / (2 * shots))
    banks = []
    for tick in (4, 12):
        e, b, left, right = solution.sol(tick * H)
        field = float(np.array([e.real, b.real]) @ K @ np.array([e.real, b.real]) / 2)
        pair_count = int(rng.binomial(shots, abs(right) ** 2))
        x_plus = int(rng.binomial(shots, (1 + 2 * (left.conjugate() * right).real) / 2))
        occupied = pair_count / shots
        interaction = coupling * e.real**2 * (2 * x_plus / shots - 1)
        interaction_error = coupling * e.real**2 * 2 * error
        assert occupied > error
        banks.append(
            {
                "tick": tick,
                "field_electric": float(e.real),
                "field_magnetic": float(b.real),
                "source_energy_loss": 8.0 - field,
                "shots_per_bank": shots,
                "occupied_counts": pair_count,
                "x_positive_counts": x_plus,
                "reported_occupied_probability": occupied,
                "reported_interaction_energy": float(interaction),
                "interaction_energy_interval": [
                    float(interaction - interaction_error),
                    float(interaction + interaction_error),
                ],
            }
        )
    first, holdout = banks
    i_lo, i_hi = first["interaction_energy_interval"]
    field_loss = first["source_energy_loss"]
    p = first["reported_occupied_probability"]
    joint_gap = [(field_loss - i_hi) / (p + error), (field_loss - i_lo) / (p - error)]
    assert joint_gap[0] < gap < joint_gap[1]
    j_lo, j_hi = holdout["interaction_energy_interval"]
    p_holdout = holdout["reported_occupied_probability"]
    loss_bounds = [
        joint_gap[0] * (p_holdout - error) + j_lo,
        joint_gap[1] * (p_holdout + error) + j_hi,
    ]
    assert loss_bounds[0] <= holdout["source_energy_loss"] <= loss_bounds[1]
    return {
        "scan_information": "fit the single gap only at tick 4, predict field loss at tick 12 from separate occupancy and X banks",
        "simultaneous_probability_error_eight_terminal_banks": error,
        "fit_and_heldout": banks,
        "inferred_combined_gap_interval": joint_gap,
        "predicted_heldout_field_loss_interval": loss_bounds,
    }


def treatment(gap, coupling):
    magnetic = 4.0
    solution = integrate(gap, coupling, magnetic)
    reversed_source = integrate(gap, coupling, -magnetic)
    controller = integrate(gap, coupling, magnetic, feedback=False)
    disconnected = integrate(gap, 0.0, magnetic)
    for arm in (solution, reversed_source, controller, disconnected):
        assert arm.success
    times = np.linspace(0, 7, 281)
    records = np.stack([reading(solution.sol(t), gap, coupling) for t in times])
    reversed_records = np.stack(
        [reading(reversed_source.sol(t), gap, coupling) for t in times]
    )
    fixed = np.stack([reading(controller.sol(t), gap, coupling) for t in times])
    off = np.stack([reading(disconnected.sol(t), gap, 0.0) for t in times])
    assert np.max(np.abs(records - reversed_records)) < 2e-10
    assert (
        np.max(np.abs(solution.sol(times)[:2] + reversed_source.sol(times)[:2])) < 2e-10
    )
    assert np.max(np.abs(records[:, 3:5] - [8.0, 1.0])) < 1e-10
    assert np.max(np.abs(off[:, :2] - [8.0, 0.0])) < 1e-10
    assert np.max(np.abs(fixed[:, 0] - 8.0)) < 1e-10
    assert np.max(fixed[:, 3]) > 8.1
    stops = []
    for time, state in zip(solution.t_events[0][:2], solution.y_events[0][:2]):
        field, pair, interaction, _, _ = reading(state, gap, coupling)
        assert abs(state[0]) < 1e-10 and abs(interaction) < 1e-16
        assert pair > 0.001
        measured_gap = (8.0 - field) / pair
        assert abs(measured_gap - gap) < 1e-8
        open_field, open_pair, open_interaction, _, _ = reading(
            controller.sol(controller.t_events[0][len(stops)]), gap, coupling
        )
        assert (
            abs(open_field - 8.0) < 1e-10
            and abs(open_interaction) < 1e-16
            and open_pair > 0.001
        )
        stops.append(
            {
                "clock": float(time),
                "face_electric": float(state[0].real),
                "face_magnetic": float(state[1].real),
                "field_energy": float(field),
                "field_loss": float(8.0 - field),
                "pair_click_probability": float(pair),
                "combined_gap_from_field_loss_and_clicks": float(measured_gap),
                "interaction_energy": float(interaction),
                "no_feedback_control_field_loss": float(8.0 - open_field),
                "no_feedback_control_pair_click_probability": float(open_pair),
            }
        )
    assert len(stops) == 2
    split_coarse = compare_split(solution.sol, gap, coupling, magnetic, 0.01)
    split_fine = compare_split(solution.sol, gap, coupling, magnetic, 0.005)
    assert split_fine[0] < 5e-5 and split_fine[0] < split_coarse[0] / 10
    return {
        "synthetic_pair_gap": gap,
        "coupling": coupling,
        "field_energy_initial": 8.0,
        "matter_initial": "vacant",
        "first_crossing_fit_and_second_held_crossing": stops,
        "discrete_observer_records": terminal_banks(solution, gap, coupling),
        "sealed_max_energy_residual": float(np.max(np.abs(records[:, 3] - 8.0))),
        "splitter_005_max_observable_difference_and_balance_residual": list(split_fine),
        "splitter_010_max_observable_difference_and_balance_residual": list(
            split_coarse
        ),
        "disconnected_max_pair_probability": float(off[:, 1].max()),
        "prescribed_field_max_total_energy_gain": float(fixed[:, 3].max() - 8.0),
        "sign_reversal_max_observable_difference": float(
            np.max(np.abs(records - reversed_records))
        ),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("camera", type=Path)
    ap.add_argument("native_receipt", type=Path)
    args = ap.parse_args()
    registered = np.array([[1 - 6 * H**2, H], [-6 * H, 1.0]])
    computed = np.column_stack([bare_flow(axis, H) for axis in np.eye(2)])
    assert np.max(np.abs(registered - computed)) < 1e-14
    print(
        json.dumps(
            {
                "archival_wiring": authenticate(args.camera, args.native_receipt),
                "source": "co-located gauge-neutral W × dual-W singlet or vacancy, plus one classical field face",
                "scope": "supplied sealed mean-energy control, no identified native single-particle mass",
                "staggered_field_step": H,
                "bare_field_step_matrix_verified": computed.tolist(),
                "arms": [treatment(gap, 1.0) for gap in (2.0, 3.5)],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
