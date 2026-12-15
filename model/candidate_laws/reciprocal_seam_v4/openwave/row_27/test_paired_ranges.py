"""Offline replay of the filter and alternating-mask comparison."""

import json
from math import exp

import numpy as np

from . import paired_ranges as p


def test_direct_transfer_and_negative_control():
    raw = json.loads(p.FILE.read_bytes())
    assert raw["source_sha256"] == p.PINS
    assert raw["settings"] == [f"{k}.{n}" for k in range(9) for n in (3, 7)]
    assert raw["copies"] == 2**22 and raw["grid"] == 10**12
    assert 216 * exp(-2 * raw["copies"] * (p.EPS - 1.1e-10) ** 2) < 5.8e-13
    result = p.compare(raw)
    assert result["max_absolute_error"] < 2.269e-6
    assert result["max_fraction_of_allowance"] < 0.06
    assert result["max_changed_error"] < 5.671e-7
    assert result["ignoring_transmission"] > 5 * result["max_allowed"]
    assert result["max_normalized_change"] < 5.1e-8
    assert result["max_squared_range_difference"] < 0.01759
    assert result["examples_D_cosh_via"][0][0] < 0.12
    assert result["examples_D_cosh_via"][1][0] > 1.99


def test_same_input_identity_and_changed_analyser():
    raw = json.loads(p.FILE.read_bytes())
    k = []
    for (a, g, _), (b, c, _), (u, v, _) in raw["df"]:
        z = (b - c + 1j * (u - v)) / 2
        k.append([[a, z], [z.conjugate(), g]])
    # For identical underlying matrices test the rule via the antisymmetric output.
    odd = np.array([0, 1, -1, 0]) / np.sqrt(2)
    k = np.array(k) / raw["copies"]
    for scale in (1, 0.5):
        gate = np.diag([scale, 1])
        m = gate @ k @ gate
        h = np.sqrt(np.linalg.det(m).real) / m[:, 1, 1].real
        z = m[:, 0, 1] / m[:, 1, 1]
        d = abs(z[:, None] - z) ** 2 + (h[:, None] - h) ** 2
        c = np.array(
            [[(odd @ np.kron(a / 2, b / 2) @ odd).real / 4 for b in m] for a in m]
        )
        denom = np.sqrt(np.outer(c.diagonal(), c.diagonal()))
        np.testing.assert_allclose(d, 2 * np.outer(h, h) * (c / denom - 1), atol=1e-13)
        if scale == 1:
            initial, before = d, c
        else:
            np.testing.assert_allclose(d, initial / 4, atol=1e-13)
            np.testing.assert_allclose(c, before / 4, atol=1e-13)
