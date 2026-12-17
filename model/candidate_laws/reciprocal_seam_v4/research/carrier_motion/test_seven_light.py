"""Independent signed field writes, detector controls and two-way calibration."""

import json
from fractions import Fraction as F

import numpy as np
from scipy.sparse import csr_matrix

from . import seven_light as m


def test_receipt():
    assert json.loads(json.dumps(m.receipt())) == m.read("seven_light")


def test_first_order_updates():
    _, C, A, _, U, slots = m.window()
    K = csr_matrix(C, dtype=float)
    # Columns 0..20 are magnetic pilots. The final seven are actual
    # held electric settings, without magnetic preparation.
    e = np.zeros((len(C), 28))
    phi = np.zeros((len(A), 28))
    phi[:, :21] = K.T @ U.T
    e[:, 22:] = -np.cumsum(U[slots].T, axis=1)
    observed = []
    report = m.read("seven_light")
    for k in range(5):
        before = e
        phi = phi - (K.T @ e) / 3
        e = e + K @ (phi / A[:, None]) / 3
        transfer = U @ e[:, :21]
        observed.append(transfer)
        increments = U @ (e[:, 21:] - before[:, 21:])
        np.testing.assert_allclose(
            3 * np.diff(increments, axis=1), transfer[:, slots], atol=1e-13, rtol=0
        )
        if k < 3:
            expected = np.array(report["outward_numerators"][k]) / m.DEN[k]
            np.testing.assert_allclose(expected, transfer, atol=2e-14, rtol=0)
    data = np.array(observed)
    # Round each measured response separately to the declared precision.
    for tag, onset, leading in report["timing"]["two_slot_leading"]:
        i, j = map(m.NAMES.index, tag)
        h = np.round(data[:, 3 * i : 3 * i + 2, 3 * j : 3 * j + 2], 6)
        p = np.convolve(h[:, 0, 0], h[:, 1, 1]) - np.convolve(h[:, 1, 0], h[:, 0, 1])
        assert np.flatnonzero(abs(p) > 4e-6)[0] + 1 == onset
        assert abs(p[onset - 1] - float(F(leading))) < 1.1e-6


def test_calibration_control():
    r = m.read("seven_light")
    for name in ("ranges_squared", "whole_tap_squared"):
        d = np.sqrt(np.array(m.read("field_seven")["panels"]["Q"][name]))
        h = np.array(r["timing"]["local_offsets"])
        T = 0.259 * d + h[:, None] + h[None, :]
        np.testing.assert_array_equal(np.ceil(T), r["timing"]["any_first"])
        assert d[0, 6] < 2 * d[2, 4]
        # A genuinely additive model recovers the ratio after arbitrary
        # separate endpoint offsets by the prescribed correction.
        T = 1.7 * d + np.arange(7)[:, None] + np.arange(7)[None, :] ** 2
        L = T + T.T - T.diagonal()[:, None] - T.diagonal()[None, :]
        np.testing.assert_allclose(L, 3.4 * d, atol=2e-14)


def test_local_filter_cancellation():
    # A signed change of basis with memory at each end.
    r = m.read("seven_light")
    tensor = np.array(r["outward_numerators"]) / np.asarray(m.DEN)[:, None, None]
    rng = np.random.default_rng(751)
    filters = rng.normal(size=(2, 7, 3, 2, 2)) * 0.12
    filters[:, :, 0] += np.eye(2)

    def logdet(i, j):
        w = tensor[:, 3 * i : 3 * i + 2, 3 * j : 3 * j + 2]
        y = np.array(
            [
                sum(
                    filters[0, i, k] @ w[n - k - l] @ filters[1, j, l]
                    for k in range(n + 1)
                    for l in range(n - k + 1)
                )
                for n in range(3)
            ]
        )
        a, b, c = (
            np.convolve(y[:, 0, 0], y[:, 1, 1]) - np.convolve(y[:, 0, 1], y[:, 1, 0])
        )[:3]
        return np.array([b / a, c / a - 0.5 * (b / a) ** 2])

    for key, v in r["magnetic"].items():
        i, j = map(m.NAMES.index, key)
        measured = logdet(i, j) + logdet(j, i) - logdet(i, i) - logdet(j, j)
        np.testing.assert_allclose(
            measured, [float(F(x)) for x in v[1:]], atol=2e-13, rtol=0
        )
