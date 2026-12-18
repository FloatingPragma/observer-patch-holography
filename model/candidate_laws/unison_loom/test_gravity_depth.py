"""Check the source comparisons and the modular first-law obstruction."""
import json

import numpy as np
import pytest
from scipy.special import ndtr, rel_entr, xlogy

from . import gravity_depth as gd
from .reader import H, S


def test_first_law_and_threshold_dependence():
    d = np.array([0., .7, .9, 2.])
    for c in (-1, 0, 1):
        def entropy(t):
            p = ndtr(t*d-c)
            return -np.sum(xlogy(p,p)+xlogy(1-p,1-p))
        t = 1.e-5
        score = gd.threshold(d,d,c)
        slope = (entropy(t)-entropy(-t))/(2*t)
        assert slope == pytest.approx(score["entropy_slope_at_full"], abs=1e-9)
        assert np.sign(slope) == np.sign(c)
        p, q = ndtr(-d-c), ndtr(-c)
        modular = np.sum(p-q)*np.log((1-q)/q)
        remainder = np.sum(rel_entr(p,q)+rel_entr(1-p,1-q))
        assert entropy(-1)-entropy(0) == pytest.approx(modular-remainder, abs=1.e-13)


def test_held_drive_difference_and_updates():
    key = "L1-6092"
    info, tape, _, _ = gd.receive(gd.HERE/"records"/key)
    d = gd.read(key)
    # Only comparison differences are available on the meter side.
    delta = tape["lo"]-tape["hi"]
    full, rivals, scale = gd.pair(info, dict(lo=delta, hi=np.zeros_like(delta)), d)
    assert len(full) == 3*gd.WINDOW
    for other in rivals.values():
        np.testing.assert_array_equal(full[:2], other[:2])
        assert np.linalg.norm(full[2]-other[2]) > 0
    # Held-response derivative from the retarded Green function of each mode.
    k = d["k"]
    angle = 2*np.arcsin(H*k/2)
    p = np.zeros(8)
    for t in range(gd.WINDOW):
        now = np.arange(t+1)[:,None]
        x = np.sum(H*np.sin((t-now)*angle)/np.sin(angle)*d["j"][:t+1],axis=0)
        end = p+d["j"][t]-H*k*k*x
        theory = np.stack([p,k*x,end])
        actual = (full-rivals["held"])[3*t:3*t+3]
        np.testing.assert_allclose(actual, theory, atol=1e-12)
        p = end
    np.testing.assert_allclose(rivals["held"][:3],rivals["updated"][:3],atol=1e-13)
    assert np.linalg.norm(rivals["held"]-rivals["updated"]) > 1
    # The fully updated off-model has zero transfer at every step.
    opening, loop, closing = rivals["updated"].reshape(-1,3,8).transpose(1,0,2)
    np.testing.assert_allclose(closing-opening, -H*k*loop, atol=1e-12)
    np.testing.assert_allclose(scale[::3], np.sqrt(S))


def test_data_likelihood_and_saved_scores():
    result = gd.run()
    saved = json.loads((gd.HERE/"gravity_depth.json").read_text())
    assert result["omit"] == saved["omit"] == "L2-6093"
    assert len(result["runs"]) == 8
    for name,run in result["runs"].items():
        assert run["active_sha256"] == saved["runs"][name]["active_sha256"]
    for label,n in [("L1",1368),("L2",2304),("shorter",1728)]:
        for kind in ("held","updated"):
            row = result[label][kind]
            assert row["n"] == n
            assert row["kl"] == pytest.approx(saved[label][kind]["kl"])
            assert row["gain"] == pytest.approx(saved[label][kind]["gain"])
            assert row["gain"] == pytest.approx((2*row["fitted"]-1)*row["kl"])
            for c, data in row["thresholds"].items():
                assert data["observed"] == saved[label][kind]["thresholds"][c]["observed"]
                assert data == pytest.approx(saved[label][kind]["thresholds"][c], abs=1e-9)
