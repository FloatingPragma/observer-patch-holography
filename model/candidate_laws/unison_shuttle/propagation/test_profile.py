"""Algebraic controls and evidence checks. No synthetic observations enter the report."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import chi2

from . import profile


def test_archive_summaries():
    report = json.loads((profile.HERE / "profile.json").read_bytes())
    assert report["alpha"] == profile.ALPHA == 0.01 / 18
    assert report["cutoff"] == profile.CUTOFF == 0.05
    assert report["variance"] == profile.VAR == 97 / 300
    assert set(report["histories"]) == set(profile.PINS)
    for key, folder in [
        (profile.larger.KEY, "level3"),
        (profile.replicate.KEY, "level3_repeat"),
    ]:
        stored = profile.larger.HERE / folder
        h = report["histories"][key]
        assert (
            h["manifest"] == sha256((stored / "manifest.json").read_bytes()).hexdigest()
        )
        pair = json.loads((stored / "receipts.json").read_bytes())[key]
        assert [x["receiver"] for x in pair] == [0, 1279]
        assert pair[0]["active_sha256"] == pair[1]["active_sha256"] == h["active"]
        assert h["seals"] == {str(x["receiver"]): x["seal"] for x in pair}
        t = pair[0]["last_repair"]
        assert h["counts"] == [t * (i + 1) // 4 - t * i // 4 for i in range(4)]
        assert [x["modes"] for x in h["bands"]] == [3, 8, 15]
        for band in h["bands"]:
            power = band["power"]
            assert power[0] >= power[1] >= power[2] >= 0
            assert [x["rank"] for x in band["tests"]] == [0, 1, 2]
            for j, test in enumerate(band["tests"]):
                np.testing.assert_allclose(test["residual"], sum(power[j:]))
                assert test["df"] == band["dimension"] * (3 - j)
                tail = chi2.sf(sum(power[j:]), test["df"])
                assert 0 < test["upper"] <= 1
                if tail == 0:
                    assert test["upper"] == 1e-300
                else:
                    np.testing.assert_allclose(test["upper"], tail, atol=0, rtol=1e-10)
                assert test["rejected"] == (tail < profile.ALPHA)


def test_affine_rank_and_basis_controls():
    rng = np.random.default_rng(198)
    m = np.r_[np.full(12, 5), np.full(60, 6)]
    U = np.linalg.qr(rng.normal(size=(len(m), 8)))[0]
    W = profile.directions(U, m)
    rotated = U @ np.linalg.qr(rng.normal(size=(8, 8)))[0]
    other = profile.independent(rotated, m)
    np.testing.assert_allclose(W @ W.T, other @ other.T, atol=1e-11)
    counts = [108, 109, 108, 109]
    # Time-varying isotropic term plus any static corner pattern.
    baseline = np.outer([1, -2, 3, 5], m) + rng.normal(size=len(m))
    control = profile.statistic(baseline, counts, W)
    np.testing.assert_allclose(control["power"], 0, atol=1e-19)
    # Both one changing pattern and additional independent directions.
    for rank in (1, 2, 3):
        data = baseline + 6 * np.eye(4)[:, :rank] @ W[:, :rank].T
        a = profile.statistic(data, counts, W)
        b = profile.statistic(data, counts, other)
        np.testing.assert_allclose(a["power"], b["power"], atol=1e-9)
        assert [row["rejected"] for row in a["tests"]] == [j < rank for j in range(3)]


def test_covariance_from_entries():
    """Check SVD normalization via direct covariance of a symmetric response matrix."""
    rng = np.random.default_rng(106)
    u = np.linalg.qr(rng.normal(size=(45, 3)))[0]
    m = np.r_[np.full(12, 5), np.full(33, 6)]
    w = profile.directions(u, m)
    assert w.shape == (45, 5)
    counts = np.array([71, 72, 71, 72])
    means = rng.normal(size=(4, len(m)))
    a, b, c = u.T
    op = (
        np.column_stack((a * b, b * c, c * a, a * a - b * b, b * b - c * c))
        / m[:, None]
    )
    covariance = profile.VAR * op.T @ op
    y = (means - np.average(means, axis=0, weights=counts)) @ op
    y *= np.sqrt(counts)[:, None]
    gram = y @ np.linalg.solve(covariance, y.T)
    expected = np.linalg.eigvalsh(gram)[::-1][:3]
    np.testing.assert_allclose(profile.statistic(means, counts, w)["power"], expected)
