"""Audit the force contrast without a simulated state or dispersion fit."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import norm

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    restoring, uniform,
)


def test_diagonal_covariance_and_shared_boundary_errors():
    for length in (2, 5, 28):
        eye = np.eye(length)
        diff = eye[:-1] - eye[1:]
        s = restoring.PRECISION
        for b in (-.12, 0., .3):
            m = .21
            cov = diff @ diff.T / (2*s) + (s*m*m/2 + b*b/(2*s))*np.eye(length-1)
            rows = []
            for v in np.eye(length-1):
                y, x, floor = uniform.components(np.zeros(length), v, m)
                rows.append(x)
            bank = np.stack(rows, axis=1)
            np.testing.assert_allclose(bank @ cov @ bank.T,
                                       np.diag(floor + b*b/(2*s)), atol=1e-12)


def test_confidence_sets_match_the_unexpanded_check():
    rng = np.random.default_rng(108)
    for x, y, variance in rng.normal(size=(45, 3)):
        for size in (1, 25):
            X, Y, var = size*x, size*y, abs(variance)
            limits = uniform.outer(Y, X, var, .1)
            values = np.linspace(-4, 4, 151)
            allowed = np.abs(Y-values*X) <= norm.isf(.05)*np.sqrt(
                var + values**2/(2*restoring.PRECISION))
            observed = [bool(uniform.intersect(limits, [(v, v)])) for v in values]
            np.testing.assert_array_equal(observed, allowed)
    assert uniform.intersect([(None, 2.), (3., None)], [(2., 3.)]) == [(2., 2.), (3., 3.)]


def test_projection_allows_zero_and_reversed_restoring_force_amid_large_side_changes():
    log, tape, _ = receive.both(1801)
    faces = log["faces"]
    surface = restoring.chart(faces)
    G = restoring.matrix(surface)
    w = np.sqrt(surface.area / surface.area.sum())
    rng = np.random.default_rng(4)
    velocity = rng.normal(size=(100, G.shape[0])) @ G
    # Pure arithmetic control. The position and rate columns need only
    # satisfy the contrast, so choose a signal unrelated to Arc frequencies.
    z = np.linspace(2., 100., len(velocity)-1)
    for b in (0., -.6, .11):
        bundle = np.zeros((len(velocity), len(w), 4))
        bundle[:-1, :, 2] = bundle[1:, :, 0] = z[:, None]*w
        bundle[:, :, 1] = 1000*velocity - b*np.r_[0., z.cumsum()][:, None]*w
        data = uniform.compare(faces, bundle)
        (lo, hi), = data["confidence"]
        assert lo < b < hi and hi-lo < .03
        if b:
            assert not (lo < 0 < hi)
    with pytest.raises(ValueError, match="pulse"):
        bundle[0, 0, 3] = 1.
        uniform.compare(faces, bundle)


def test_archived_gains_and_replay():
    root = Path(__file__).parent
    records = json.loads((root / "uniform.json").read_bytes())
    original = json.loads((root / "width.json").read_bytes())
    for row, control in zip(records["runs"], original["runs"], strict=True):
        assert row["active"] == control["active"] and row["manifest"] == control["manifest"]
        assert len(row["position"]) == min(row["writes"]-1, uniform.BAND)
        if row["run"] == "L2-1803":
            log, tape, _ = receive.both(1803)
            replay = uniform.compare(log["faces"], tape["rate"])
            for name in ("rate_difference", "position", "noise_floor"):
                np.testing.assert_allclose(row[name], replay[name], atol=1e-10)
