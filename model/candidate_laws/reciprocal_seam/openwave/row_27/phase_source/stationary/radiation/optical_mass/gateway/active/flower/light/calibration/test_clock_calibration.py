"""Test the clock inverse with direct two-exit comparisons."""

import json
import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.light.calibration import (  # noqa: E402
    clock as c,
)


def test_calibration():
    m = c.light.r.m
    x, weights = m.a.gate.quadrature(128)
    for counts in c.TICKETS.values():
        p, d = c.shares(counts)
        point, hand = c.calibrations(p, d)

        def observed(b):
            value = 0
            for j, n in zip([1, -1, 2, -2], counts, strict=True):
                z = 4 * abs(j) * (b / c.K + x * np.sqrt(-2 * np.log(c.V)))
                red, _ = m.exits(z, j, -1)
                blue, _ = m.exits(z, j, 1)
                overlap = np.sum(red.conj() * blue, axis=-1) @ weights
                value -= (
                    n / sum(counts) * (overlap * np.exp(-1j * c.H)).imag / (c.D * c.H)
                )
            return value

        ref = observed(0)
        np.testing.assert_allclose(
            [observed(-8 * j) - ref for j in (1, 2)], point, atol=1e-14, rtol=0
        )
        for g, ref_hand in zip(c.G, hand, strict=True):
            v = 0
            for j, n in zip([1, -1, 2, -2], counts, strict=True):
                u = 4 * j * g
                v += (
                    np.sign(j)
                    * n
                    / sum(counts)
                    * (ref - (observed(u) + observed(-u)) / 2)
                )
            np.testing.assert_allclose(v * c.S / c.D, ref_hand, atol=1e-14, rtol=0)


def test_predictions():
    c.light.r.check(c.run(), json.loads((c.HERE / "readings.json").read_text()))
