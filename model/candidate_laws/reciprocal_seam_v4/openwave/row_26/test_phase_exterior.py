"""Verify causal zeros, charge probabilities and the independent initial lottery."""

import json
from math import hypot, pi, sin

import numpy as np

from . import phase_exterior as p


def test_phase_and_held_point():
    report = p.report()
    saved = json.loads(p.OUT.read_text())
    for k in set(report) - {"trials"}:
        np.testing.assert_allclose(report[k], saved[k], atol=1e-12, rtol=0)
    model, order = p.m.rt.guide(1)
    U = np.column_stack([model.evolve(5, np.eye(11)[j])[order] for j in order])
    z = U[0, 0] * U[1, 0].conjugate()
    assert abs(z - complex(*report["quadrature"])) < 1e-12
    assert max(abs(U[p.m.OUTSIDE, 0])) == 0
    x = U[:, 0].copy()
    x[0] *= -1
    assert abs(abs((U @ U @ x)[8]) ** 2 - report["opposite_K"]) < 1e-12
    assert abs(report["opposite_generator_change"] - pi * z.real) < 1e-12
    for phase, r, stored in zip(
        (1, complex(*report["phase"])), report["trials"], saved["trials"], strict=True
    ):
        v = U[:, 0].copy()
        v[0] *= phase
        for field in r:
            np.testing.assert_allclose(r[field], stored[field], atol=1e-12, rtol=0)
        for field in ["second", "third"]:
            v = U @ v
            np.testing.assert_allclose(abs(v) ** 2, r[field], atol=1e-12, rtol=0)
    assert 0.3868 < report["gain"] < 0.3869
    assert abs(report["K_at_twelve"] - report["K_contrast"]) < 1e-12
    assert 0.23647 < report["C_at_eleven"] < 0.23648
    assert 0.10400 < report["BC_odd_at_ten"] < 0.10401
    assert -0.24370 < report["GA_odd_at_six"] < -0.24369
    assert report["K_contrast"] > 0.064 and report["entropy_error"] < 0.015
    assert abs(report["trials"][0]["third"][8] - 0.08015) < 0.00001
    np.testing.assert_allclose(
        report["trials"][0]["odd"], report["trials"][1]["odd"], atol=1e-12, rtol=0
    )
    for v, w in p.m.decode(json.loads(p.m.INPUT.read_text())).values():
        assert abs(w[8] - report["trials"][0]["third"][8]) < 0.000213
        assert (
            abs(
                p.m.H(p.m.coarse(v))
                - p.m.H(p.m.coarse(np.array(report["trials"][1]["second"])))
                - report["gain"]
            )
            < 0.0005
        )


def test_whole_outside_distribution():
    report = p.report()
    g = pi / 4
    w = hypot(g, 1 / 216)
    prob = (g * sin(w) / w) ** 2
    assert abs((1 - prob) * (1 - 2 * prob) / prob**2 - report["lottery_G"]) < 1e-12
    assert report["lottery_gain"] > 0.257
    T, _ = p.m.transfer()
    # G cannot be replaced by a mixture of the other ten sharp origins at the same stop.
    score = T[3] - T[8] / 4 - 2 * T[9]
    assert score[0] > 0.04687 and max(score[1:]) < 0.02344
