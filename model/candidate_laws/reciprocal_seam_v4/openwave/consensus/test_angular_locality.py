"""Controls for the directional gain and spacelike interval."""

import json
from math import pi, cos, sqrt

import numpy as np
import pytest

from . import angular_locality as a


def test_single_delay_and_direct_angles():
    q, n = 16, 256
    u = np.arange(-q, q + 1) / q
    responses = a.screen.ordered(a.screen.apparatus(q + q // 2))
    np.testing.assert_allclose(
        responses.imag, np.r_[0, -0.5, np.zeros(len(responses) - 2)], rtol=0, atol=1e-13
    )
    total = 0
    # Sum only the two measurable neighbour appointments per h, no circle formula.
    for h in range(q // 4, q // 2 + 1):
        for k in (h + 1, h - 1):
            v = u[k + q]
            for i in range(n):
                y = sqrt(1 - v * v) * cos(2 * pi * (i + 0.25) / n)
                total += (
                    (1 if abs(y) < v else -1)
                    * (k - h)
                    * (0.25 if h in (q // 4, q // 2) else 0.5)
                    / n
                )
    assert abs(total - a.trial(q)["raw"][0][1]) < 1e-13


def test_both_sectors():
    q = 32
    g = a.table(q, q * q)
    sector = np.array([[0.5, 0.5], [0.5, -0.5]])
    matrix = sector @ a.measure(a.screen.apparatus(q + q // 2), g) @ sector.T
    np.testing.assert_allclose(
        matrix, np.diag([0.2265625, -0.2265625]), rtol=0, atol=1e-14
    )
    with pytest.raises(ValueError):
        a.table(q + 1, q)
    with pytest.raises(ValueError):
        a.table(q, q, "unknown")


def test_refinements():
    for report in (json.loads(a.OUT.read_text()), a.report()):
        limit = report["limit"]
        assert 0.4511 < limit < 0.4512
        for d in report["trials"]:
            q = d["sweeps_per_unit"] // 5
            matrix = np.array(d["raw"])
            assert np.max(abs(matrix.diagonal())) < 1e-12
            assert abs(matrix[0, 1] + d["y_axis"]) < 1e-12
            assert abs(d["z_axis"]) + abs(d["phase_erased"]) < 1e-12
            assert d["ring_error"] <= d["quadrature_bound"]
            assert abs(matrix[0, 1] - a.stencil(q)) <= 8 / q**2
            assert abs(matrix[0, 1] - limit) < 15 / q**2
