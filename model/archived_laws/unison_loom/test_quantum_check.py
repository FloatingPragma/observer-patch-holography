"""Check the reset instrument, opening probabilities and noise conversion."""
import json

import numpy as np
import pytest
from scipy.stats import chi2

from . import quantum_check as qc
from . import reader
from .connection import Y


def test_instrument_complete_both_outcomes_reset():
    u = np.arange(25).reshape(5, 5)+1j*np.eye(5)
    rho = u @ u.conj().T
    rho /= rho.trace()
    for home in [0, 1]:
        ops = qc.kraus(home)
        complete = np.einsum("ajki,ajkl->il", ops.conj(), ops)
        np.testing.assert_allclose(complete, np.eye(5), atol=1e-14)
        for k, p in zip(ops, qc.projectors(home), strict=True):
            branch = (k @ rho @ k.conj().transpose(0, 2, 1)).sum(axis=0)
            expected = np.trace(p @ rho)*np.outer(qc.RESET, qc.RESET.conj())
            np.testing.assert_allclose(branch, expected, atol=1e-14)


def test_independent_ray_replay_on_actual_opening():
    for name in ["L1-6092", "L2-8093"]:
        info, tape, signs, _ = qc.receive(qc.HERE/"records"/name)
        delta = (tape["lo"][0]-tape["hi"][0])/2
        ids, p, mixed = qc.hand_prediction(info, np.sqrt(qc.S)*delta)
        bare = {"lo":delta[None, :], "hi":-delta[None, :]}
        replayed = reader.replay(info, bare, signs != 0, stop=1)
        np.testing.assert_array_equal(ids, np.flatnonzero(signs[0]))
        np.testing.assert_allclose(p, replayed["prob"][0, ids], rtol=0, atol=1e-13)
        assert np.sum(abs(p-mixed)) > 1.


def test_projected_modes_and_normalization():
    info, _, _, _ = qc.receive(qc.HERE/"records"/"L1-7092")
    u, gain = qc.electric_modes(info)
    d, _ = qc.design(info)
    c = qc.loops(info, d)
    k = (c / (abs(c).sum(axis=0)/6)) @ c.T
    # Check the whole electric covariance in seam coordinates without choosing
    # a basis inside repeated eigenspaces.
    covariance = (u*gain) @ u.T
    norm = -np.trace(Y @ Y).real/5
    scale = np.trace(Y[:3, :3]).imag**2/norm
    assert scale == pytest.approx(6.)
    np.testing.assert_allclose(d @ covariance, 0., atol=1e-13)
    np.testing.assert_allclose(u.T @ u, np.eye(41), atol=1e-13)
    np.testing.assert_allclose(covariance@covariance@(np.eye(len(k))-qc.H**2*k/4),
                               (scale/2)**2*k, atol=1e-11)


def test_variance_inversion_and_finite_boundary():
    y = np.array([3., .2, -4., .5])
    expected = y@y/chi2.ppf(.05, len(y))-qc.NOISE
    assert qc.upper(y)["upper95"] == pytest.approx(expected)
    assert qc.upper(np.zeros_like(y))["upper95"] == 0.
    gain = np.array([.1, 4., 5., .25])
    upper = qc.upper(y, gain)["upper95"]
    statistic = np.sum(y**2/(qc.NOISE+upper*gain))
    assert chi2.cdf(statistic, len(y)) == pytest.approx(.05)


def test_all_receipts_and_saved_bounds():
    out = qc.run()
    saved = json.loads((qc.HERE/"quantum_check.json").read_text())
    assert out["omit"] == saved["omit"] == "L2-6093"
    assert out["L2"]["independent"]["rank"] == 1920
    assert out["L2"]["cycle"]["rank"] == 644
    assert out["L2"]["signs"]["asked"] == 623
    def compare(a, b):
        if isinstance(b, dict):
            assert a.keys() == b.keys()
            for k in b:
                compare(a[k], b[k])
        elif isinstance(b, float):
            assert a == pytest.approx(b, rel=1e-9, abs=1e-10)
        else:
            assert a == b
    compare(out, saved)
