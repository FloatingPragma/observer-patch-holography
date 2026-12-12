"""Independent open-chain propagation and controls for the one-kick comparison."""

from math import cos, hypot, pi, sin, sqrt, tan

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import rate_reading as rate


def test_source_and_resolution():
    assert rate.report() == rate.RECEIPT.read_text()
    result = rate.run()
    assert result["entrance"] == [2661, 2663] and result["readers"] == [5017, 5019]
    assert result["boundary_amplitude"] < 1.6e-12
    errors = result["prospective"]
    assert errors["failure_bound"] < .01
    assert errors["discrepancy_error"] < 1.11e-5
    for row in result["panels"]:
        assert row["discrepancy"] > 2*errors["discrepancy_error"]
        assert row["signal"] > .026
        for key in ("cell_keep", "return_keep", "calibration_keep"):
            assert row["probabilities"][key] == pytest.approx(1/33, abs=1e-12)


@pytest.mark.parametrize("gain", (1., .5))
def test_open_path_and_common_shift(gain):
    # Dense propagation with both end corrections and an independently selected ray.
    j = np.arange(66)
    adj = np.eye(66, k=1) + np.eye(66, k=-1)
    h = gain*(np.diag(adj.sum(axis=1))-adj)/2 + np.diag((-1.)**j/24)
    phase, bank = (expm(-1j*t*h) for t in (3, 4))
    for q in (1/18, pi/66):
        kick = np.exp(1j*q*j)
        data = rate.acquire(kick, gain)
        shifted = rate.acquire(kick, gain, offset=5)
        assert shifted == pytest.approx(data, abs=1e-12)
        measured = rate.decode(q, data)
        g = gain*sin(q)
        energy = hypot(g, 1/24)
        spinor = np.array([energy+1/24, g])
        start = (1j)**j*kick*spinor[j%2]/(sqrt(33)*np.linalg.norm(spinor))
        p, s = abs((phase@start)[32:34])**2
        r = (p-s)/(p+s)
        v = 66/4*np.sum(abs((bank@start)[33:])**2-abs(start[33:])**2)
        k = -np.angle(np.vdot(start[32:34], (phase@start)[32:34])*np.exp(3j*(gain+1/24)))/3
        expected = (energy-1/24, 1/(24*energy), gain*g*cos(q)/energy)
        np.testing.assert_allclose((k, r, v), expected, rtol=0, atol=2e-12)
        np.testing.assert_allclose([measured[x] for x in ("K", "r", "v")],
                                   expected, rtol=0, atol=2e-12)
        assert measured["inferred_scale"] == pytest.approx(1/24, abs=1e-12)
        assert measured["ratio"] == pytest.approx(q/tan(q), abs=1e-12)
        assert q*q/3 < 1-measured["ratio"] < q*q/(3*(1-q*q/6))


def test_positive_shell_and_no_interference():
    q, mass, speed = 1/18, .09, .73
    E = hypot(mass, q*speed)
    turn = 3*(E-mass)
    control = dict(X=(1+cos(turn))/2, Y=(1-sin(turn))/2, even=(1+mass/E)/2,
                   before=.5, after=.5+4*speed**2*q/(66*E))
    reading = rate.decode(q, control)
    assert reading["discrepancy"] == pytest.approx(0, abs=1e-14)
    assert reading["inferred_scale"] == pytest.approx(mass, abs=1e-14)
    with pytest.raises(ValueError):
        rate.decode(q, dict(control, X=.5, Y=.5))
