"""Cross-check the leaf readout against an independent isolated-contact solve."""

import json
from itertools import product
from math import log

import numpy as np
import pytest
from scipy.linalg import expm

from . import rail_shellphase as s


def test_replay():
    assert s.make() == json.loads((s.HERE / "rail_shellphase.json").read_bytes())


def test_leaf_without_transfer():
    # The two-dimensional AJ Hamiltonian includes 1 and 2 units of field.
    h = np.diag([1.0, 2.0]) / 108 + s.RATE * np.array([[1.0, -1.0], [-1.0, 1.0]])
    transfer = expm(-1j * h)
    for a, b in (
        (0.25, 0.38 + 0.1j),
        (0.21j, -0.12 + 0.35j),
        (0.19, 0.12j + 0.02),
        (0.3, -0.4),
    ):
        base = np.array([a, b])
        marked = base * [1, -1]
        U = (transfer @ base)[1]
        B = (transfer @ marked)[1]
        z, _, work = s.local_work(abs(b) ** 2, abs(U) ** 2, U.conjugate() * B)
        np.testing.assert_allclose(z, np.conj(a) * b, atol=1e-13, rtol=0)
        energy = (np.vdot(base, h @ base) - np.vdot(marked, h @ marked)) / 2
        np.testing.assert_allclose(energy, work, atol=1e-13, rtol=0)


def test_sensitivity():
    raw = json.loads((s.HERE / "rail_shellphase.json").read_bytes())
    for row in raw["panels"].values():
        a, b = row["J_7"], row["J_8_unmarked"]
        z = complex(*row["X_Y_at_J_8"])
        nominal = row["F_to_U_active_generator"]
        for x, y, v, w in product((-s.LIMIT, s.LIMIT), repeat=4):
            got = s.local_work(a + x, b + y, z + complex(v, w))[2]
            assert abs(got - nominal) < s.ENERGY_ERROR
        assert s.local_work(a, b, z.conjugate())[2] < 0 < nominal
    u, _ = s.coupling()
    with pytest.raises(ValueError):
        s.local_work(0.2, 0.2, 0.2 - 2 * abs(u) ** 2 * 0.2)


def test_unread_lottery():
    # Check arbitrary subsequent colour-blind operations in a smaller example.
    a = np.array([0.5, 0.5j, 1 / np.sqrt(2)])
    b = a * [1, 1, -1]
    F = np.column_stack([a, b]) / np.sqrt(2)
    U = np.column_stack([a, a]) / np.sqrt(2)
    B = np.column_stack([b, b]) / np.sqrt(2)
    R = (U @ U.conj().T + B @ B.conj().T) / 2
    np.testing.assert_allclose(F @ F.conj().T, R, atol=1e-15)
    for M in (np.eye(3), np.array([[0.1, 0.2j, -0.7], [0.2, 0.1, 0]])):
        assert np.isclose(
            np.linalg.norm(M @ F) ** 2,
            (np.linalg.norm(M @ U) ** 2 + np.linalg.norm(M @ B) ** 2) / 2,
        )
    for x in (0, 0.25, 0.5, 1):
        minus = lambda Z: abs(Z[-1] @ np.array([1, -1])) ** 2 / (2 * abs(a[-1]) ** 2)
        for other in (U, B):
            assert np.isclose((1 - x) * minus(F) + x * minus(other), 1 - x)


def test_information_slopes():
    eps = 1e-6

    def derivative(f, x):
        return (f(x + eps) - f(x - eps)) / (2 * eps)

    d = json.loads((s.HERE / "rail_shellphase.json").read_bytes())
    for row in d["panels"].values():
        q = row["odd_probabilities"]
        odd = derivative(lambda x, q=q: s.entropy(q["F"] * (1 - x) + q["U"] * x), 0.5)
        assert abs(odd - row["odd_entropy_slope_F_to_U_at_half"]) < 1e-9
        assert (
            abs(
                row["J_7"] * derivative(s.entropy, 0.25)
                - row["internal_entropy_slope_at_quarter"]
            )
            < 1e-9
        )
        assert s.entropy(0.5) == log(2)
    rows = d["independent_law_check"]["replace_F"]
    assert rows["R"]["generator_slope"] == 0
    assert rows["U"]["generator_slope"] == -rows["B"]["generator_slope"]
