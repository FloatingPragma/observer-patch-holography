"""Independent least-squares and zero-information controls for local sensitivities."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import reference as ref


def test_projection():
    rng = np.random.default_rng(831)
    n = 13
    slopes = rng.normal(size=(n, 2, 2))
    phase = rng.normal(size=(n, 2))
    row = ref.project(slopes, phase)
    nuisance = np.zeros((n, 2, n + 1))
    nuisance[np.arange(n), :, np.arange(n)] = phase
    nuisance[:, :, -1] = slopes[:, :, 0]
    design = nuisance.reshape(-1, n + 1)
    response = slopes[:, :, 1].ravel()
    fit = np.linalg.lstsq(design, -response, rcond=None)[0]
    residual = response + design @ fit
    assert fit[-1] == pytest.approx(row["delta_per_g"])
    assert residual @ residual == pytest.approx(row["remaining"])


def test_constant_exposure_hides_rate():
    # A common exposure makes the rate and exposure tangents collinear,
    # including for noncommuting operations on the turn sequence.
    rng = np.random.default_rng(390)
    mat = rng.normal(size=(5, 2, 5, 5)) + 1j * rng.normal(size=(5, 2, 5, 5))
    turns = np.linalg.qr(mat)[0]
    d = dict(
        i=np.array([0, 1]),
        j=np.array([1, 0]),
        first=np.array([1, 3]),
        t=np.array([5, 5]),
    )
    p, tangent, checks = ref.slopes(d, turns, np.full((5, 2), 0.25))
    np.testing.assert_allclose(tangent[:, 1], -0.25 * tangent[:, 0], rtol=0, atol=1e-13)
    for check in checks:
        np.testing.assert_allclose(check, tangent, rtol=0, atol=2e-6)
    assert np.all((p > 0) & (p < 1))
    row = ref.project(tangent[None], np.array([[1.0, -1.0]]))
    assert row["delta_per_g"] == pytest.approx(0.25)
    assert row["remaining"] < 1e-24


def test_receipt():
    result = json.loads((ref.HERE / "reference.json").read_bytes())
    assert (
        result["records"]
        == sha256((ref.HERE / "records.json").read_bytes()).hexdigest()
    )
    assert set(ref.ROOTS) == set(result["histories"])
    total = 0
    for seed, r in result["histories"].items():
        d = ref.clock.load(seed)
        ids = ref.phase.groups(d)
        assert len(ids) == r["pairs"]
        total += len(ids)
        exact = r["analytic"]
        assert r["nominal_error"] < 1e-10
        assert 0 < exact["remaining"] < exact["reciprocal"] < exact["fixed"]
        assert exact["remaining"] == pytest.approx(
            exact["retained"] * exact["reciprocal"]
        )
        for key, h in zip(r["differences"], ref.STEPS, strict=True):
            assert key["h"] == h
            for name in ("fixed", "reciprocal", "remaining", "delta_per_g"):
                assert key[name] == pytest.approx(exact[name], rel=1e-4)
        # Independent coarser g slope from released grid. Confirm within the
        # central-difference error for the finite trigonometric bandwidth.
        p = d["grid"][:, 64]
        sigma = np.sqrt(p * (1 - p))
        g = 32 * (d["grid"][:, 65] - d["grid"][:, 63]) / sigma
        bandwidth = np.pi / 6 * ref.pairs.law.RATIO * d["exposure"]
        bound = np.linalg.norm(bandwidth**3 / (6 * 64**2 * sigma))
        assert abs(np.sqrt(exact["fixed"]) - np.linalg.norm(g)) <= bound + 1e-9
    assert total == 5317
