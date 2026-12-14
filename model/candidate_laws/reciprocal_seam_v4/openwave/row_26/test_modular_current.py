"""The boundary identity uses exact small Gaussian integers on all colour words."""

import json
from itertools import product

import numpy as np

from . import modular_current as m
from ...runner import check


def test_replay():
    check(m.run(), json.loads(m.OUT.read_bytes()))


def test_arbitrary_launch_and_both_starting_counts():
    words = list(product(range(3), repeat=3))
    i = np.eye(27, dtype=complex)
    x = i - i[[words.index((a, c, b)) for a, b, c in words]]
    y = i - i[[words.index((b, a, c)) for a, b, c in words]]
    # x=2X, y=2Y, j=4 i[X,Y], a=2A and b=2B.
    j = 1j * (x @ y - y @ x)
    a, b = 2 * i - (1 + 1j) * x, 2 * i - (1 + 1j) * y
    for u, v, h, sgn in [(a, b, y, 1), (b, a, x, -1)]:
        f = v @ u
        np.testing.assert_array_equal(f.conj().T @ f, 16 * i)
        np.testing.assert_array_equal(
            2 * (4 * j + u.conj().T @ j @ u), sgn * (f.conj().T @ h @ f - 16 * h)
        )
    # R(3A)-R(A) = Im <YX> since the repeat effect is (3I-Y)/4.
    triple = a @ a @ a
    np.testing.assert_array_equal(
        16 * a.conj().T @ y @ a - triple.conj().T @ y @ triple, 64 * j
    )


def test_prediction_and_marks():
    data = json.loads(m.OUT.read_bytes())
    assert data["identified_spacetime_flux"] is None
    for name, trial in data["trials"].items():
        weight = trial["prior_repeat_difference"]
        for k, row in enumerate(trial["before_A_B"]):
            d = row["ports"][0] - row["ports"][1]
            assert abs(d - (-1) ** (k + 1) * weight) < 1e-13
            assert abs(row["repeat_16"][1] - row["repeat_16"][0] - d) < 1e-13
            for key in ("marked", "marked_repeat_16"):
                assert abs(row[key][1] - row[key][0]) < 1e-13
        assert abs(sum(trial["fixed_modular_current"])) < 1e-13
        if name == "reference":
            assert weight > 0.01409
        if name == "same_pairs":
            assert weight < -0.000073
        if name == "equal_channels":
            assert abs(weight) < 1e-14


def test_entropy_slope_by_direct_partial_trace():
    visits = m.clock.a.layer_matrices()
    f, _, x, _ = m.clock.d.setup(visits)
    raw = json.loads(m.clock.c.OUT.read_bytes())
    data = json.loads(m.OUT.read_bytes())
    s = data["fixed_s"]
    for name in ("reference", "same_pairs"):
        rho = sum(
            w * r
            for w, r in zip(raw[name]["weights"], m.clock.d.branches(f), strict=True)
        )

        def entropy(t):
            gate = np.eye(27) + np.expm1(-1j * t * s) * x
            pair = np.trace(
                (gate @ rho @ gate.conj().T).reshape(9, 3, 9, 3), axis1=1, axis2=3
            )
            p = np.linalg.eigvalsh(pair)
            return -p @ np.log(p)

        for value in data["trials"][name]["fixed_modular_current"]:
            h = 1e-4
            assert abs((entropy(h) - entropy(-h)) / (2 * h) - value) < 1e-9
            rho = visits[0] @ rho @ visits[0].conj().T
