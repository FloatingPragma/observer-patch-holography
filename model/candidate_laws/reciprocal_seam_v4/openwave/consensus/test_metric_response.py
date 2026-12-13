"""Independent checks on the one-colour record and stationary phase Hessian."""

import json
from pathlib import Path

import numpy as np

from . import metric_response as m


def test_deposited_controls():
    result = m.read()
    m.check(result, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    for key, s in (("reference", 0), ("hidden_plus", 1), ("hidden_minus", -1)):
        row = result["trials"][key]
        np.testing.assert_allclose(row["marked_at_3"], 2 / 13, atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            row["predicted_port_differences"], [s / 32, 5 * s / 128], atol=1e-14, rtol=0
        )
        assert abs(row["opposite_second"] + s * (np.pi / 4) ** 2) < 1e-13


def angles(a, b):
    # Repeated-colour words with one minority. Local rotations by spectral calculus.
    eye = np.eye(3)
    u = eye
    for t, diff in [(a, eye[1] - eye[2]), (b, eye[0] - eye[1])]:
        h = (5 / 108) * eye + (np.pi / 4) * np.outer(diff, diff)
        values, basis = np.linalg.eigh(h)
        u = (basis * np.exp(-1j * t * values)) @ basis.T @ u
    return np.sort(-np.angle(np.linalg.eigvals(u)))


def test_phase_derivatives_and_delayed_differences():
    gates = m.d.a.layer_matrices()
    f = m.d.setup(gates)[0]
    predictions = []
    for rho in m.d.branches(f):
        r = m.d.repeat(rho, gates[0])
        l2 = m.local.binary(rho, f)
        row = m.predict(r, l2, np.pi / 4)
        for n, guess in enumerate(row["predicted_port_differences"]):
            a, b = m.ports(rho, gates, n)
            assert abs(a - b - guess) < 1e-14
        predictions.append(row)
    step = 1e-4
    for key, sign in [("common_second", 1), ("opposite_second", -1)]:
        d2 = (
            angles(1 + step, 1 + sign * step)
            - 2 * angles(1, 1)
            + angles(1 - step, 1 - sign * step)
        ) / step**2
        np.testing.assert_allclose(d2, [r[key] for r in predictions], rtol=0, atol=1e-6)
    mixed = sum(
        i * j * angles(1 + i * step, 1 + j * step) for i in (-1, 1) for j in (-1, 1)
    ) / (4 * step**2)
    np.testing.assert_allclose(
        mixed, [r["mixed_partial"] for r in predictions], atol=1e-6, rtol=0
    )


def test_identical_neighbours_and_alternating_counterexample():
    u, w = visits = m.d.a.layer_matrices()
    ref, _, hidden, _ = m.local.directions(visits)
    for gate in [np.eye(27), u, w]:
        hidden = gate @ hidden @ gate.conj().T
        for k in (0, 1):
            np.testing.assert_allclose(m.d.a.pair(hidden, k), 0, atol=1e-14, rtol=0)
    alt = np.eye(27) - 26 * ref
    false = m.predict(m.d.repeat(alt, u), m.local.binary(alt, w @ u), np.pi / 4)
    assert false["opposite_second"] > 6
    a, b = m.ports(alt, visits, 1)
    assert abs(a - b) < 1e-14


def test_stationary_pair_response_to_other_duration():
    # Diagonalize the perturbed sweep. Follow the same branch weights.
    u, _ = visits = m.d.a.layer_matrices()
    _, _, x, y = m.d.setup(visits)

    def odd(t):
        v = np.eye(27) + (np.exp(-1j * np.pi / 2 * (1 + t)) - 1) * y
        f = v @ (u / u[0, 0])
        v0, basis = np.linalg.eig(f)
        answers = []
        for z in [1, (np.sqrt(7) - 3j) / 4, (-np.sqrt(7) - 3j) / 4]:
            block, _ = np.linalg.qr(basis[:, np.abs(v0 - z) < 0.01])
            answers.append(np.trace(block.conj().T @ x @ block).real / block.shape[1])
        return (
            np.array(
                [
                    5 / 13 - 1 / 12,
                    4 / 13 + (1 + np.sqrt(7)) / 24,
                    4 / 13 + (1 - np.sqrt(7)) / 24,
                ]
            )
            @ answers
        )

    step = 1e-5
    p1, p2 = odd(step), odd(-step)
    assert abs((p1 - p2) / (2 * step) - np.pi / 28) < 1e-9

    def entropy(p):
        return -p * np.log(p / 3) - (1 - p) * np.log((1 - p) / 6)

    assert (
        abs((entropy(p1) - entropy(p2)) / (2 * step) - np.log(9 / 8) * np.pi / 28)
        < 1e-9
    )
