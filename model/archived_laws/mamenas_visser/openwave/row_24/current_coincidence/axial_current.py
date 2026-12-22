"""Test a collective axial counter against a separate signed boundary crossing record."""

import numpy as np
from scipy.linalg import null_space

from ...observer_atlas.smart_batch.records import counts, radius
from ...row_11.large_slice.lepton_search import direct_x_arrival as donor


def generator_test(port):
    # A conserved additive marked-orbital reading has to survive every
    # allowed ordinary booking with the opposite sector at its other end.
    eye = np.eye(3)
    constraints = []
    settings = []
    for edge in donor.work.lab.law.LABELLING:
        if port not in edge:
            continue
        for count in range(9):
            turn = donor.work.lab.sim.rotation(*edge, count)[3:, 3:]
            constraints.append(np.kron(turn.T, turn.conj().T) - np.eye(9))
            settings.append([*edge, count])
    matrix = np.vstack(constraints)
    scalar = eye.flatten(order="F") / np.sqrt(3)
    np.testing.assert_allclose(matrix @ scalar, 0, atol=1e-13)
    basis = null_space(matrix, rcond=1e-10)
    assert basis.shape == (9, 1)
    np.testing.assert_allclose(abs(basis[:, 0].conj() @ scalar), 1)
    return dict(
        settings=settings,
        singular_values=np.linalg.svd(matrix, compute_uv=False).round(12).tolist(),
    )


def readings(mark, clear, turn, active, reverse):
    # Launch in the calibrated axial chart of the formation click receiver.
    # Terminal charge and flux counters use fresh copies. The flux meter
    # reads a marked-stock crossing and its launch-axis calibration.
    ray = np.array([1, 0, 0])
    q = abs(ray @ mark) ** 2
    turned = turn[3:, 3:] @ mark
    q_after = abs(ray @ turned) ** 2 if active else q
    if reverse:
        before, after = [0, q], [0, q_after]
    else:
        before, after = [q, 0], [q_after, 0]
    wave = np.outer(np.r_[np.zeros(3), mark], np.r_[clear, np.zeros(3)]).astype(complex)
    if reverse:
        wave = wave.T
    operator = turn if active else np.eye(6)
    out = donor.serve(wave, operator, "native", 1, 1)
    remote = out[3:, :3] if reverse else out[:3, 3:]
    # Independently reduce the two terminal local projectors on the joint
    # service output and compare with the calibrated single-port forecast.
    measured = [
        float(np.vdot(out[3, :], out[3, :]).real),
        float(np.vdot(out[:, 3], out[:, 3]).real),
    ]
    np.testing.assert_allclose(measured, after, atol=1e-13)
    return before, measured, float(np.vdot(remote, remote).real)


def acquire():
    frame, clear, turn, record = donor.booking()
    panels = {}
    for name, mark in (("formed_X", frame[:, 0]), ("axial", np.eye(3)[0])):
        for reverse in (False, True):
            for active in (True, False):
                before, after, crossed = readings(mark, clear, turn, active, reverse)
                panels[
                    f"{name}_{'reverse' if reverse else 'forward'}_{'ordinary' if active else 'parked'}"
                ] = [*before, *after, crossed]
    # Source-off uses clear input stocks and the marked-sector discriminator.
    blank = np.outer(np.r_[clear, np.zeros(3)], np.r_[clear, np.zeros(3)])
    out = donor.serve(blank, turn, "native", 1, 1)
    panels["source_off"] = [
        0,
        0,
        float(np.linalg.norm(out[3:, :]) ** 2),
        float(np.linalg.norm(out[:, 3:]) ** 2),
        0,
    ]
    # A retained, zero-turn exchange on a sharp axial launch calibrates the
    # counter with a known moving unit, using both recorded signs.
    axial = np.outer(np.r_[np.zeros(3), np.eye(3)[0]], np.r_[clear, np.zeros(3)])
    retained = [donor.serve(axial, np.eye(6), "retained", s, 1) for s in (1, -1)]
    local = sum(np.linalg.norm(w[3, :]) ** 2 for w in retained)
    remote = sum(np.linalg.norm(w[:, 3]) ** 2 for w in retained)
    crossed = sum(np.linalg.norm(w[:3, 3:]) ** 2 for w in retained)
    panels["retained_axial_forward"] = [1, 0, local, remote, crossed]
    np.testing.assert_allclose([local, remote, crossed], [0.5, 0.5, 0.5])
    shots = 2**23
    stations = []
    for seed in (240517, 240521):
        rng = np.random.default_rng(seed)
        data = {}
        for arm, law in panels.items():
            hits = [int(counts(rng, [p, 1 - p], shots)[0]) for p in law]
            assert np.max(abs(np.array(hits) / shots - law)) < radius(shots)
            data[arm] = hits
        actual = np.array(data["formed_X_forward_ordinary"]) / shots
        assert actual[0] - actual[2] - 2 * radius(shots) > 0
        assert actual[1] == actual[3] == actual[4] == 0
        stations.append(
            dict(
                seed=seed,
                counts=data,
                formed_loss_interval=[
                    actual[0] - actual[2] - 2 * radius(shots),
                    actual[0] - actual[2] + 2 * radius(shots),
                ],
            )
        )
    return dict(
        booking=record,
        axes=[
            "before_left",
            "before_right",
            "after_left",
            "after_right",
            "marked_crossing_in_launch_direction",
        ],
        starts_per_independent_counter=shots,
        simultaneous_radius=radius(shots),
        probabilities={k: np.round(v, 12).tolist() for k, v in panels.items()},
        stations=stations,
        marked_orbital_commutant=generator_test(record["source"]),
    )
