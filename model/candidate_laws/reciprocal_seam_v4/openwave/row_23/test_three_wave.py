"""Contact action, algebraic compatibility and held three-mark readings."""

import json

import numpy as np
import sympy as s

from . import three_wave as w


def test_factorization_requires_additivity_in_exchange_coordinate():
    a, b, c = s.symbols("a b c", real=True)
    e = s.eye(3)
    p, q = [s.Matrix(w.swap(j).astype(int)) for j in (0, 1)]
    left = (e + s.I * a * p) * (e + s.I * b * q) * (e + s.I * c * p)
    right = (e + s.I * c * q) * (e + s.I * b * p) * (e + s.I * a * q)
    assert (left - right - s.I * (a + c - b) * (p - q)).expand() == s.zeros(3)
    assert p != q
    for j in range(2):
        for d in (3, 6):
            b = w.crossing(d, j, 1)
            sym = (np.eye(3) + w.swap(j)) / 2
            odd = np.eye(3) - sym
            phase = 2 * np.arctan(1 / d)
            np.testing.assert_allclose(b, sym * np.exp(-1j * phase) - odd, atol=1e-14)
            np.testing.assert_allclose(b @ w.crossing(-d, j, 1), np.eye(3), atol=1e-14)


def test_seed_prediction_and_same_pilots_control():
    saved = json.loads(w.OUT.read_bytes())
    current = w.report()
    for k in current:
        if k != "readings":
            np.testing.assert_allclose(current[k], saved[k], rtol=0, atol=2e-10)
    assert abs(current["calibration"] - 1) < 1e-10
    for name, t in current["readings"].items():
        old = saved["readings"][name]
        assert t.keys() == old.keys()
        for k, x in t.items():
            np.testing.assert_allclose(old[k], x, rtol=0, atol=2e-10)
        assert t["min_without_seed"] > 0.13
        if name == "v4":
            assert t["coefficient_error"] < 1e-9
            assert t["later_residual"] < 1e-11
            assert t["max_held_error"] < 1e-11
            assert max(t["singular"][15:]) < 1e-10
        else:
            assert t["max_held_error"] > 0.08
            assert t["later_residual"] > 0.1

        # Recompute one held complex entry from the other 15 output means and launch.
        def unpack(key):
            return np.array(t[key]) @ [1, 1j]

        scale = np.array(saved["norms"])
        e = complex(*saved["sweep"])
        weights = w.prediction(1)
        given = unpack("late_example")
        guess = (
            e**3 * (scale * unpack("initial_example")) @ weights
            - (scale[3:] * given[3:]) @ weights[3:]
        ) / scale[0]
        np.testing.assert_allclose(
            guess, unpack("forecast_first_tap"), rtol=0, atol=1e-10
        )
        assert (abs(guess[0] - given[0]) < 1e-10) == (name == "v4")


def test_triple_quadrature_has_no_other_contribution():
    # The local product kills words with the wrong colour and changes
    # the number of marked sites by an odd integer. Only blank to 322 remains.
    x = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    y = 1j * np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    v = np.eye(3)[[0, 2, 1]]
    op = np.kron(v @ (x + 1j * y) @ v, np.kron(x, x))
    channel = [0, 22, 16, 14]  # blank and permutations of 322 in base three
    assert np.count_nonzero(op[np.ix_(channel, channel)]) == 1
    assert op[0, 22] == 2
