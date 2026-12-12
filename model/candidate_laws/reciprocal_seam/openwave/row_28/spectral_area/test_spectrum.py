"""Compare the spectrum instrument with independent field, chart and mode tests."""

import json
from fractions import Fraction
from math import pi, sqrt

import numpy as np
import pytest
from scipy import sparse

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as direct,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area import read as r


def test_rim_recurrence():
    chart, _, s, _ = r.source.sphere(1)
    idx = [0, 2]
    data = r.launch(s, idx, 20, 1 / 3)
    actual = np.array(
        [
            direct.readbacks(
                chart.curl, list(map(Fraction, chart.areas)), {i: 1}, [i], 19
            )
            for i in idx
        ],
        dtype=float,
    )[:, :, 0]
    np.testing.assert_allclose(actual.T, data, atol=1e-13, rtol=0)


def test_weights_and_step_change():
    s, _ = r.chart(1, "registered")
    for h in [1 / 3, 1 / 4]:
        first, second = r.launch(s, list(range(len(s.areas))), 2, h)
        found = r.calibrate(s.curl, first, second)
        np.testing.assert_allclose(found, h * h / (2 * s.areas), rtol=1e-12)
    # A two-face graph with all sides shared fails identifiability.
    two = sparse.csr_matrix([[1.0, -1.0], [-1.0, 1.0]])
    assert np.linalg.matrix_rank((two.T @ two).power(2).toarray()) == 1


def test_individual_lines():
    phi = np.array([0, 0.05, 0.11, 0.40, 0.98, 1.17])
    z = 1 - np.cos(phi)
    returns = z * np.cos((np.arange(r.N)[:, None] + 0.5) * phi) / np.cos(phi / 2)
    np.testing.assert_allclose(
        np.stack([r.weights(m) for m in r.WINDOWS]) @ returns,
        r.spectral_area(z),
        atol=2e-7,
        rtol=1e-8,
    )
    x = 4 / (np.array(r.WINDOWS) + 5)
    np.testing.assert_allclose(r.adjacent(99 - 14 * x), 99)


def test_torus_and_records():
    data = json.loads((r.HERE / "record.json").read_text())
    assert data["manifest"] == r.checks()["manifest"]
    assert all(c["low_band_resolved"] for b in data["banks"] for c in b["comparisons"])
    a, b, t = data["banks"][3:6]
    # Six lowest plane waves coincide, while two rim records resolve one peak.
    z = 2 * (1 - np.cos(2 * pi / 50)) / 9
    np.testing.assert_allclose(t["audit_angles"][:6], np.arccos(1 - z), rtol=1e-8)
    assert len(t["comparisons"][-1]["bins"]) == 1
    assert t["comparisons"][-1]["seed"] == pytest.approx(pi / sqrt(3), rel=0.01)
    first, mid, last = a["comparisons"]
    assert first["seed"] < 0.85
    for c in [mid, last]:
        assert c["bins"] == [562, 570, 577]
        assert len(c["first_bins"]) == 5
        assert 1 < c["one_bin"][0] < c["seed"] < c["one_bin"][1] < 1.03
        assert 0 < c["low_fraction"] < 0.0006
        assert 1.017 < c["seed_without_low"] < 1.018
    assert b["comparisons"][-1]["seed"] < 1
