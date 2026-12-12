"""An independent wave calculation with only the alternating cycle and hand."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.virial.compare import (
    compare,
)

HERE = Path(__file__).resolve().parent


def test_held_contact():
    data = json.loads((HERE / "contrasts.json").read_text())
    computed = compare()
    for key in ("collective", "localized"):
        np.testing.assert_allclose(
            computed[key]["contrasts"], data[key]["contrasts"], atol=2e-11
        )
    receipt = json.loads((HERE.parents[1] / "readings.json").read_text())
    a = np.exp(-np.mean(receipt["calibration"]["kernel"]) / 72)
    weights = np.tile([a**16, a], 5)

    def advance(t, port):
        term = np.eye(10, dtype=complex)[port]
        total = term.copy()
        for k in range(1, 18):
            term = (0.5j * t / k) * (
                np.roll(weights * term, 1) + weights * np.roll(term, -1)
            )
            total += term
        return total

    for sample, t in enumerate([0, 0.5, 1]):
        u, v = advance(t, 0), advance(t, 1)
        # On rim contact 2 the lower can hop L0-R0 and the hole R2-L3.
        predicted = sum(
            weights[i]
            * (u[i] * v[i + 1].conjugate() + v[i] * u[i + 1].conjugate()).real
            / 5
            for i in (0, 5)
        )
        assert abs(data["localized"]["contrasts"][sample][2] - predicted) < 2e-12
    assert data["localized"]["second_difference"][2] < -2 * computed["material_error"]
