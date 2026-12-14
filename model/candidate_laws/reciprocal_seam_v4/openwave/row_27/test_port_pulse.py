from fractions import Fraction as F
import json

import numpy as np

from ..row_26.history_check import compare
from . import port_pulse as t

DATA = json.loads(t.OUT.read_bytes())


def test_direct_forward_prediction_and_blind_detector():
    compare(t.read(), DATA, ("rates", "odd"))
    rates = np.array(DATA["rates"]) / t.UNIT
    pred = np.array(
        [[float(F(x)) for x in row] for row in DATA["predicted_aligned_contrast"]]
    )
    assert DATA["predicted_aligned_contrast"] == [
        ["0", "0"],
        ["0", "0"],
        ["-741/4000000", "741/4000000"],
    ]
    signed = rates[:, 0] - rates[:, 1]
    np.testing.assert_allclose(
        signed[2] - signed[0],
        pred[:, :, None] * np.array([1, -0.5, 0]),
        atol=3e-10,
        rtol=0,
    )
    np.testing.assert_allclose(rates[:, :, :, :, 2], 1 / 3, atol=1e-10, rtol=0)
    np.testing.assert_allclose(rates[:, 2], 1 / 3, atol=1e-10, rtol=0)
    assert min(abs(pred[2])) > 4 * 0.00004


def test_sign_cost_and_contact_control():
    w = np.array(DATA["odd"]) / t.UNIT
    np.testing.assert_allclose(w[:, 0], w[:, 1], atol=2e-10, rtol=0)
    delta = (w[:, 0] - w[:, 2]) * np.pi / 2
    first = np.pi * (1 - 3 * w[:, 2, 0, 0]) * (1 - np.cos(t.ANG)) / 12
    np.testing.assert_allclose(delta[:, 0, 0], first, atol=3e-10, rtol=0)
    assert (first > 0.01151).all()
    np.testing.assert_allclose(
        delta[2].ravel()[:-1], delta[0].ravel()[:-1], atol=4e-10, rtol=0
    )
    assert -0.000028 < delta[2, 2, 1] - delta[0, 2, 1] < -0.000027


def test_injection_and_collective_address_control():
    p, q, r = t.rays()
    assert abs(abs(p.conj() @ r) ** 2 - 1 / 3) < 1e-14
    initial = (p + q) / np.sqrt(2)
    analyser = (1j * p + q) / np.sqrt(2)
    states, _ = t.h.h.distributions()
    for sign in (1, -1):
        u = t.exposure(sign * t.ANG)
        assert abs(abs(np.vdot(analyser, u @ initial)) ** 2 - (0.5 + sign / 4)) < 1e-14
        common = np.kron(np.kron(u, u), np.kron(np.kron(u, u), u))
        for rho in states:
            np.testing.assert_allclose(
                common @ rho @ common.conj().T, rho, atol=1e-14, rtol=0
            )
