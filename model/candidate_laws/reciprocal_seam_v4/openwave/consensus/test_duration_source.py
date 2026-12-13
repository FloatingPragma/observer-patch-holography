"""Independent checks of the three-repeat source and its blind direction."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import duration_source as s


def test_receipt():
    result = s.read()
    s.check(result, json.loads(Path(s.__file__).with_suffix(".json").read_bytes()))
    assert 0.0645 < result["branch_test"]["determinant"] < 0.0646
    assert result["branch_test"]["determinant_error"] < 0.016
    a, b = [result["trials"]["transverse_" + word] for word in ("plus", "minus")]
    assert abs(a["repeat_at_16"][0] - b["repeat_at_16"][0]) > 0.071
    np.testing.assert_allclose(a["plus_real_imag"], b["plus_real_imag"], atol=2e-14)
    np.testing.assert_allclose(
        a["conserved_from_repeats"] + b["conserved_from_endpoints"],
        4 / 13,
        atol=2e-14,
        rtol=0,
    )


def test_gaussian_integer_recurrence_and_sharp_error():
    # Integer entries throughout, using 2^n times the odd projectors at count n.
    eye = np.eye(27)
    grid = np.arange(27).reshape(3, 3, 3)
    a, b = [eye[grid.swapaxes(j, j + 1).ravel()] for j in (1, 0)]
    c = a @ b @ a
    k = 7 * eye - 3 * (a + b) - c - 1j * (b @ a - a @ b)  # 14 Q
    gate = eye
    history = []
    for j, swap in enumerate([a, b, a, b, a]):
        history.append(gate.conj().T @ (eye - swap) @ gate)
        gate = (eye + 1j * swap) @ gate
        if j >= 2:
            total = 8 * history[-3] + 6 * history[-2] + 2 * history[-1]
            np.testing.assert_array_equal(total, k * 2**j)
    z = 7 * (eye - a) - k
    np.testing.assert_array_equal(z @ z, 14 * (2 * eye - a @ b - b @ a))
    np.testing.assert_array_equal(k @ z + z @ k, 14 * z)
    np.testing.assert_array_equal(k, np.rint(14 * s.setup(s.a.layer_matrices())[1]))


def test_repeat_and_endpoints_without_colour_symmetry():
    rng = np.random.default_rng(1326)
    state = s.a.triple() @ (rng.normal(size=27) + 1j * rng.normal(size=27))
    rho = s.a.project(state / np.linalg.norm(state))
    gates = s.a.layer_matrices()
    result = s.records(rho, gates, np.pi / 4)
    assert np.ptp(result["repeat_at_16"]) > 0.005
    assert np.ptp(result["conserved_from_repeats"]) < 1e-13
    assert np.ptp(result["conserved_from_endpoints"]) < 1e-13


def test_duration_derivative_from_phase_continuation():
    # One repeated-colour sector by position of the third colour.
    e = np.eye(3)
    h = [
        (5 / 108) * e + (np.pi / 4) * np.outer(row, row)
        for row in (e[2] - e[1], e[1] - e[0])
    ]

    def angles(d):
        product = e
        for matrix in h:
            values, basis = np.linalg.eigh(matrix)
            product = (basis * np.exp(-1j * values * d)) @ basis.T @ product
        return np.sort(-np.angle(np.linalg.eigvals(product))) / 2

    step = 1e-5
    slope = (angles(1 + step) - angles(1 - step)) / (2 * step)
    expected = 5 / 108 + np.pi / 4 * np.array([0, 1 - 1 / sqrt(7), 1 + 1 / sqrt(7)])
    np.testing.assert_allclose(slope, expected, atol=1e-9, rtol=0)
    assert abs(slope[1] - angles(1)[1]) > 0.0645


def test_transverse_variation_holds_local_colours_fixed():
    gates = s.a.layer_matrices()
    _, q, x, _ = s.setup(gates)
    trial = s.a.triple() / 26 + (x - q) / (52 * s.NORM)
    for gate in [np.eye(27), *gates, *gates]:
        trial = gate @ trial @ gate.conj().T
        for k in range(3):
            moved = np.moveaxis(trial.reshape((3,) * 6), [k, k + 3], [0, 3])
            local = np.einsum("abcdbc->ad", moved)
            np.testing.assert_allclose(local, np.eye(3) / 3, rtol=0, atol=1e-14)
