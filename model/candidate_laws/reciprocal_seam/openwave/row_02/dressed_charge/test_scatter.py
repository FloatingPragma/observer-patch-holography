"""Independent coordinate equations, channel counts, flux and recoil controls."""

from fractions import Fraction
from math import cos, pi, sin, tan

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import scatter as s


@pytest.mark.parametrize("r", s.CASES+(-1/18,))
@pytest.mark.parametrize("gain", (1., .5))
def test_positions_and_charge_current(r, gain):
    sol = s.match(r, contact=gain)
    psi = sol.amplitude
    # Act on each ordered word using the dressed transpositions at its occupied links.
    l = np.arange(-3, 5)[:, None]
    u = l+np.r_[np.arange(-6, 0), np.arange(1, 7)]
    a = psi(l, u)
    near = abs(l-u) == 1
    h = (s.M*(-1.)**l-2)*a
    for step in (-1, 1):
        h += .5*np.where(l+step == u, 0, a-psi(l+step, u))
        h += .5*np.where(u+step == l, 0, a-psi(l, u+step))
    h += near*gain/2*(a-psi(u, l))
    np.testing.assert_allclose(h, sol.energy*a, atol=1e-11, rtol=0)
    np.testing.assert_allclose(psi(l+2, u+2), a*np.exp(2j*r), atol=1e-11, rtol=0)
    np.testing.assert_array_equal(psi(l, l), 0)

    transmitted = cos(r)*sum(t.weight for t in sol.outgoing if t.side == 1)
    j = np.arange(2)
    for n in (-20, -3, 1, 6, 28):
        z = psi(j, j+n).conj()*(psi(j, j+n+1)+psi(j-1, j+n))
        assert np.sum(z).imag == pytest.approx(transmitted, abs=1e-10)
    swapped = gain*psi(j, j-1).conj()@psi(j-1, j)
    assert swapped.imag == pytest.approx(transmitted, abs=1e-10)


def test_open_channels():
    assert s.discriminant(Fraction(632853, 10**6)) < 0
    assert s.discriminant(Fraction(632854, 10**6)) > 0
    for r in s.CASES+(.68, .69):
        sol = s.match(r)
        x, y = sin(r), cos(r)
        modes = [t for t in sol.outgoing if t.p is not None]
        assert len(modes) == (4 if s.discriminant(x) > 0 else 2)
        assert all(t.branch == 1 for t in modes)
        assert sol.reflected.p < 0 and sol.reflected.velocity < 0
        for t in modes:
            a = tan((pi/2+r-t.p)/2)
            cubic = np.polyval([x*(s.M+x), y*(s.M+2*x), x*(s.M-x), s.M*y], a)
            assert abs(a*cubic) < 1e-8
        assert abs(s.match(r, .5).reflected.weight-sol.reflected.weight) > .1
    sol = s.match(1.)
    assert sol.reflected.weight == pytest.approx(.5072309771)
    assert sum(t.weight for t in sol.outgoing if t.velocity < 0) > .80
    assert s.match(-1/18).reflected.branch == -1


def test_reversal_and_clock():
    report = s.run()
    for r, est in zip(s.CASES, report["estimates"], strict=True):
        t = s.match(r).reflected
        assert est["reversal"][0] < t.weight < est["reversal"][1]
        assert est["unit_mass"][0] < s.M < est["unit_mass"][1]
        for mass in (s.M, 2*s.M):
            wave = s.match(r, mass=mass).reflected
            angle = -wave.p-pi/2
            assert 0 < angle < r
            observed = (1+cos(r+angle))/(1/sin(angle)-1/sin(r))
            assert abs(observed-mass) < 1e-10
    fit = report["phase"]
    assert fit["squared_gain"][0] < 1 < fit["squared_gain"][1]
    assert fit["mass"][0] < s.M < fit["mass"][1]
    assert all(lo < 0 < hi for lo, hi in fit["held_residuals"])
    assert all(lo > 0 for lo, _ in report["pitch"]["held_residuals"])
    assert report["estimates"][-1]["continuum"][0] > report["estimates"][0]["continuum"][1]
    with pytest.raises(ValueError, match="incidence"):
        s.infer(s.detect(s.match(-1/18), np.random.default_rng(42)))
    incomplete = report["counts"][0]
    incomplete[1][0] = (0, 0, s.SHOTS)
    with pytest.raises(ValueError, match="No reversal"):
        s.infer(incomplete)
