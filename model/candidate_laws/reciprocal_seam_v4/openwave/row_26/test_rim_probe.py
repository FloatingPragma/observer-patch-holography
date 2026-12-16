"""Signed probe vs survey labels, and the effect of feeding a label into the load."""

from math import pi

import numpy as np
from scipy.linalg import expm

from . import pair_rim
from ..row_23 import guide_price


def test_survey_reversal_and_material_control():
    links = guide_price.waves.wiring(False)
    assert guide_price.waves.PATH[4:6] == (1239, 1238)
    exchange = (pi / 4) * np.array([[1, -1], [-1, 1]])
    eye = np.eye(2)
    # Two colour inputs, with the probe always starting on the left.
    launch = np.kron([[1], [0]], eye)
    rates = {}
    for f in (-1, -2):
        row, _ = guide_price.measure(links, f)
        p, u = row["transfer"], row["odd"]
        delta = ((f + 3) ** 2 - f**2) / 108
        h = exchange + np.diag([0, delta])
        # Evolve the summed generator on this contact and an active colour
        # contact. Pull back both probe effects on the entire colour block.
        out = expm(-1j * (np.kron(h, eye) + np.kron(eye, exchange))) @ launch
        transfer = out[2:]
        odd = (out[:2] - out[2:]) / np.sqrt(2)
        for branch, prob in ((transfer, p), (odd, u)):
            np.testing.assert_allclose(
                branch.conj().T @ branch, prob * eye, rtol=0, atol=1e-13
            )
        rates[f] = np.array([p, u])
        assert abs(guide_price.decode(p, u)[2] - delta) < 1e-12
    assert abs(rates[-1][0] - rates[-2][0]) < 1e-13
    assert rates[-2][1] - rates[-1][1] > 0.0176
    # Opposite surveyed placements. A controller that changes f also changes
    # the signed response, with no dependence on a guide outcome.
    for d in (1 / 16, 1 / 8):
        survey = [
            pair_rim.rim(side * d, pair_rim.R)["scores"]["dipole"] for side in (1, -1)
        ]
        assert abs(survey[0] + survey[1]) < 1e-7 and survey[0] > 12000
        bias = (1 / (16 * d)) ** 2
        for feed in (False, True):
            scores = []
            for side in (1, -1):
                weight = (1 + side * bias) / 2 if feed else 1
                p, u = weight * rates[-1] + (1 - weight) * rates[-2]
                scores.append((pi / 4) * (1 - 2 * u) / p)
            contrast = (scores[0] - scores[1]) / 2
            assert abs(contrast - (bias / 36 if feed else 0)) < 1e-12
