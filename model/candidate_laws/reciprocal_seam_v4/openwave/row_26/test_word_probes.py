"""Ensure the full transmitter calculation applies even to asymmetric pairs."""

import numpy as np
import pytest

from . import word_angles as angles
from . import word_survey as survey


@pytest.mark.parametrize(
    "check",
    [
        survey.test_effects,
        survey.test_receiver,
        survey.test_clock,
        angles.test_transfer,
        angles.test_replay,
    ],
    ids=["effects", "receiver", "clock", "angles", "replay"],
)
def test_word_checks(check):
    check()


def test_twin_axes_with_unequal_relay_and_receiver():
    # After A the two colours are 0,1. Neither marginal is tracial.
    # Compare both directions through all four live holders on B and A.
    pair = np.diag(np.arange(9) == 1).astype(float)
    gate = np.eye(9) - (1 + 1j) * survey.P
    evolution = np.kron(np.eye(3), np.kron(gate, np.eye(3))) @ np.kron(gate, gate)
    flip = np.arange(9).reshape(3, 3).T.ravel()
    for left, ordered in [(True, pair), (False, pair[np.ix_(flip, flip)])]:
        predicted = angles.transfer(survey.incident(ordered), angles.effects())
        raw = np.zeros_like(predicted)
        for j, (x, axes) in enumerate(angles.frame()):
            for k, a in enumerate(axes):
                probe = (np.outer(x, a.conj()) + np.outer(a, x.conj())) / 2
                first, second = (
                    (probe, np.eye(3) / 3) if left else (np.eye(3) / 3, probe)
                )
                start = np.kron(first, np.kron(pair, second))
                final = evolution @ start @ evolution.conj().T
                for i, b in enumerate(axes):
                    meter = np.outer(x, b.conj()) + np.outer(b, x.conj())
                    end = (
                        np.kron(np.eye(9), np.kron(meter, np.eye(3)))
                        if left
                        else np.kron(np.eye(3), np.kron(meter, np.eye(9)))
                    )
                    raw[j, i, k] = np.vdot(end, final).real
        np.testing.assert_allclose(raw, predicted, atol=2e-14, rtol=0)
        reversed_result = angles.transfer(
            survey.incident(ordered[np.ix_(flip, flip)]), angles.effects()
        )
        assert abs(predicted - reversed_result).max() > 0.01
