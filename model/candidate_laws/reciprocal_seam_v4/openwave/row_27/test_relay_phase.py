"""Native chart replay, independently predicted return gains and error budgets."""

import json
from math import asin, pi, sqrt

import numpy as np

from . import relay_phase as m
from ..row_26.history_check import compare
from ..row_26.test_contact_clock import native

DATA = json.loads(m.OUT.read_bytes())


def test_native_and_replay():
    replay = m.read()
    assert replay["controls"] == DATA["controls"]
    compare(replay, DATA, tuple(m.SETTINGS))
    a, b = native()
    dep = m.twirl(m.first.pair.launch()[0])
    for j in (0, 1):
        for setting in ("bare", "opposed", "290", "291"):
            before, after = m.SETTINGS[setting][1 - j]
            measured = m.run(dep, (a, b), j, before, after)
            saved = np.array(DATA["arms"]["psi"][setting][1 - j]) / m.UNIT
            assert abs(measured - saved).max() < 6e-11


def returns(name, setting):
    raw = np.asarray(DATA["arms"][name][setting]) / m.UNIT
    assert np.all((raw >= 0) & (raw <= 1))
    signal = raw[:, :, 0] - raw[:, :, 1]
    return signal[:, :, 0] + 1j * signal[:, :, 1]


def test_two_site_twirl_and_held_prediction():
    layers, states = m.cases()
    first = json.loads(m.first.OUT.read_bytes())
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    t = (np.eye(243) + 1j * np.eye(243)[m.first.pair.SWAP[2]]) / (1 + 1j)
    for key, r in states.items():
        reduced = t @ m.twirl(r) @ t.conj().T
        pair = np.einsum("aibajb->ij", reduced.reshape(3, 9, 9, 3, 9, 9))
        # For the six stationary sources use only the already deposited sign readings.
        if key == "blind":
            p = 1
        else:
            p = np.mean(first["arms"][key]["outer_inner"]) / m.first.UNIT
            f = layers[1] @ layers[0]
            assert np.linalg.norm(f @ r - r @ f) < 1e-11
        s = 1 - 2 * p
        assert abs(pair - ((3 - s) * np.eye(9) + (3 * s - 1) * swap) / 24).max() < 1e-10
        for label, angles in m.SETTINGS.items():
            (a, b), (c, d) = np.exp(1j * pi * np.array(angles) / 6)
            forward, reverse = returns(key, label)
            mark = np.array([1, -1])
            assert abs(forward - mark * a * b / 4).max() < 1.6e-10
            assert (
                abs(reverse - d * ((1 - 3 * p) + (5 - 3 * p) * mark * c) / 32).max()
                < 1.6e-10
            )
            assert (
                abs(
                    np.angle(
                        (forward[0] - forward[1])
                        / (reverse[0] - reverse[1])
                        / ((a * b) / (c * d))
                    )
                )
                < 2e-9
            )
    assert DATA["arms"]["psi"] == DATA["arms"]["conjugate"]
    assert returns("blind", "bare")[1, 0] == 0
    assert returns("blind", "bare")[1, 1] == -0.125
    assert returns("psi", "opposed")[1, 0].imag > 0.0078


def test_resolution_and_shell_sign():
    eps = 1e-6 + 1 / m.UNIT
    err = 2 * sqrt(2) * eps
    assert asin(4 * err) + asin(16 * err) < 0.000057
    assert asin(4 * err) + asin((64 / 7) * err) < 0.000038
    assert 2048 * err < 0.0058

    def gain(key):
        a, b = returns(key, "bare")[1]
        return abs(a - b) / 2

    assert 1024 * (gain("reference") - gain("psi")) == 16
    assert abs(1024 * (gain("odd") - gain("Y")) - 9.6) < 1e-8
