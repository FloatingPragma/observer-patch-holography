"""Check the inference on received records and the algebra on analytic controls."""

import copy
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import ncx2

from .. import records
from . import read


def test_family_and_inversion():
    archived = json.loads(read.OUT.read_text())
    assert read.TAIL * 16 * 16 == read.FOLLOWUP_TAIL * 16 * 2 == 0.01
    for policy, cuts, missing_loop, directional, current in (
        ("shuttle", 639, 6, 1, 7),
        ("spindle", 539, 5, 2, 6),
    ):
        rows = [v for k, v in archived["cases"].items() if k.startswith(policy + "/")]
        assert len(rows) == 8 and sum(r["cuts"] for r in rows) == cuts
        assert sum(r["checks"]["no_loop"]["rejected"] for r in rows) == missing_loop
        assert sum(r["followup_current"]["interval"][0] > 0 for r in rows) == current
        assert (
            sum(all(b["power_interval"][0] == 0 for b in r["bands"]) for r in rows)
            == directional
        )
        for r in rows:
            for name in ("blank", "both", "no_current"):
                assert not r["checks"][name]["rejected"]
            lo, hi = r["followup_current"]["interval"]
            assert lo < 1 < hi
            assert 0 < r["corrected_drop"] < r["curvature_drop"]
            assert np.isclose(r["corrected_drop"] * 0.75, r["boundary_threshold"])
            for ell, band in enumerate(r["bands"], 1):
                low, high = band["power_interval"]
                df = r["cuts"] * (2 * ell + 1)
                scale = r["cuts"] / read.VAR
                np.testing.assert_allclose(
                    ncx2.cdf(band["score"], df, high * scale), read.TAIL
                )
                p = ncx2.sf(band["score"], df, low * scale)
                if low:
                    np.testing.assert_allclose(p, read.TAIL)
                else:
                    assert p >= read.TAIL
                assert band["lower"] == max(low, band["directional_floor"]) <= high


def test_adjacent_covariance():
    # Test the full precision matrix independently of the sine transform.
    for n in (1, 2, 17):
        for extra in (0.0, 0.73):
            diff = np.diff(np.eye(n + 1), axis=0)
            cov = read.VAR * (diff @ diff.T + extra * np.eye(n))
            w = read.whiten(np.eye(n), extra)
            np.testing.assert_allclose(w @ cov @ w.T, np.eye(n), atol=5e-14)
    zero = np.zeros((4, 3))
    assert read.multiplier(zero, zero, 0) is None
    assert read.changes(zero + 100, 0.1)["rejected"]
    assert read.band_limits(zero + 2, zero)["directional_floor"] == 0.0


def test_received_openings_and_actual_addresses():
    key = "shuttle/L2-114093/quiet"
    manifest = json.loads((records.ROOT / "manifest.json").read_bytes())
    info, data, _, seals = records.receive(records.ROOT, key, manifest["cases"][key])
    assert [s["receiver"] for s in seals] == [0, 319]
    # Strip closing results, opening contrasts and all other private predictors.
    common = (data["lo"] + data["hi"]) / 2
    only = dict(lo=common, hi=common, lab=data["lab"], rate=data["rate"])
    row = read.read(info, only)
    expected = json.loads(read.OUT.read_text())["cases"][key]
    np.testing.assert_allclose(row["curvature_drop"], expected["curvature_drop"])
    np.testing.assert_allclose(
        row["checks"]["both"]["score"], expected["checks"]["both"]["score"]
    )
    # Deliberately read every write in the first ballot order.
    bad = copy.copy(only)
    bad["lab"] = np.broadcast_to(info["partners"], only["lab"].shape)
    with pytest.raises(ValueError, match="opposite receipts disagree"):
        read.read(info, bad)


def test_unseen_monopole():
    # At the cut the monopole has value z*r^2 and zero time derivative.
    # Per unit solid angle its contribution to improved energy is negative.
    z = 2.0
    K = quad(lambda r: 0.5 * r**2 * (2 * z * r) ** 2, 0, 1)[0]
    F = z * (2 * z)
    np.testing.assert_allclose(K - F / 3, -4 * z**2 / 15)
    assert 1 + K - F / 3 < 0
    for ell in (1, 2):
        coeff = np.zeros(ell + 1)
        coeff[-1] = 1
        integral = quad(lambda x: np.polynomial.legendre.legval(x, coeff), -1, 1)[0]
        assert abs(integral) < 1e-13
