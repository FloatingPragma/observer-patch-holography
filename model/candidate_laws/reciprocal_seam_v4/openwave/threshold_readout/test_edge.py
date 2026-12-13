"""Independent checks of the all-sweep bound and the right profile."""

import numpy as np
import pytest
from scipy.linalg import schur

from ...runner import check
from . import edge as e

SAVED = e.saved(e)
IV = e.IV


def test_replay():
    check(e.read(), SAVED)


def test_margins():
    d = IV.mpf(".47")
    assert (IV.sin(3 * d) / (6 * IV.sin(d / 2))) ** 2 < 0.5
    g = IV.mpf(".79")
    y = IV.sin(g + 0.04) / IV.sin(g)
    z = IV.exp(IV.mpf(".277"))
    assert y > (z + 1 / z) / 2
    assert SAVED["bound"]["spectral_bound"] < 0.002308
    assert SAVED["bound"]["probability_bound"] < 0.0031
    for row in SAVED["pulses"]:
        assert abs(row["predicted"] - row["far"]) < 1e-11
    a, b, c, d, h = SAVED["pulses"]
    assert c["far"] < b["far"] < 0.000031 < 0.20 < a["far"] < h["far"] < d["far"]
    assert h["phase"] > c["edge"] > b["edge"] > c["phase"] > a["edge"] > d["edge"]


def test_return_polynomial_on_live_guide():
    s = e.s
    layers = s.wire()["layers"]
    U = s.sweep(layers, 2 / 9, s.G)
    v = s.launch(layers, 0.81, s.G)
    z = v.copy()
    for a, b in SAVED["ports"]:
        z = U @ z
        assert abs(np.vdot(v, z) - ((2 * a - 1) + 1j * (2 * b - 1))) < 1e-12
    t, basis = schur(U, output="complex")
    phase = -np.angle(t.diagonal())
    diff = np.angle(np.exp(1j * (phase - 0.55)))
    prob = abs(basis.conj().T @ v) ** 2
    kernel = abs(np.exp(1j * diff[:, None] * np.arange(6)).mean(axis=1)) ** 2
    mean = prob @ (2 - 2 * kernel) ** 3
    assert abs(mean - SAVED["bound"]["polynomial_mean"]) < 1e-12
    inside = abs(diff) <= 0.47
    assert prob[~inside].sum() <= mean and inside.any()
    mass = (abs(basis[s.R + e.DEPTH :, inside]) ** 2).sum(axis=0)
    assert mass.max() < SAVED["bound"]["line_bound"]
    # The recurrence includes the first holder on the right of the detuned cut.
    profile = abs(basis[s.R :, :]) ** 2
    d = np.diff(profile, axis=0)
    y = np.sin(s.G - (phase - 10 / 9) / 2) / np.sin(s.G)
    np.testing.assert_allclose(
        d[:-2] + d[2:], (4 * y**2 - 2) * d[1:-1], atol=3e-13, rtol=0
    )


def test_edge_both_sides():
    below, above = SAVED["lines"]
    assert below["bounds"]["y"][0] > 1 > above["bounds"]["y"][1]
    assert below["far"] < 0.000005 < 0.47 < above["far"]
    for row in (below, above):
        low, high = row["bounds"]["normalized_price"]
        assert 0.9974 < low < 1 < high < 1.0026
    with pytest.raises(ValueError):
        e.local(below["left"], [0.0, 0.0, 0.0, 0.0], IV.pi / 4)
