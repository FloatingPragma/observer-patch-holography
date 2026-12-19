"""Cross-check the noise, gain profile, coupled experiment and proposed hand read."""
from itertools import product
from math import cos, exp, pi, sin, sqrt

import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.stats import chi2

from . import action_clock as ac, clock, pulse_clock as pc, thermal
from .test_partner import routes
from .test_thermal import design, direct, saved


@pytest.fixture(scope="module")
def result():
    return ac.report()


def test_noise_and_gains(result):
    assert 10**106 < result["shifted"]["power"] < 10**107
    assert result["shifted"]["hand"]+result["shifted"]["analogue"] < 1.05e-14
    assert result["reports"] == 10080 and result["exchanges"] == 6307
    source = saved("reciprocal")
    assert result["lower"] == pytest.approx(source["transfer"]["all"]["lower"])
    meter = result["bounds"]["meter"]
    assert .00375 < meter["tails"][3] < .00376
    assert .26 < meter["combined"] < .27
    assert .01702 < meter["variable"]["limit"] < .01703
    assert .00537 < meter["unit"]["limit"] < .00538
    assert .06294 < result["bounds"]["quiet"]["variable"] < .06295
    assert meter["variable"]["rates"] == {"ordinary":28, "turn":336, "consent":7012}
    assert meter["vertices"] == 10
    assert 11361 < result["analogue"] < 11362 and 1043 < result["hand"] < 1044


def test_replay(result):
    # Rebuild the readings from the other implementation. QR on the
    # original reports avoids inversion of the fitted covariance.
    data = result["bounds"]["meter"]
    own = np.zeros(4)
    threshold = 0.
    by_run = {}
    for key in ac.cf.bookings():
        info, tape, signs = ac.cf.delivery(key)
        basis = ac.surface.frame(info)
        values = direct(info, tape, signs, basis)
        paths = routes(info, basis)[1]
        variance = np.zeros(len(signs))
        norm = 0.
        for i, band in enumerate(thermal.BANDS):
            j = i if key.startswith("L1") else 2+i
            k, a = basis["k"][band][0], basis["alpha"][band][0]
            u = design(k, a, len(values)//3)
            q, _ = np.linalg.qr(u)
            y = q.T @ values[:, band]
            own[j] += (y*y).sum()
            x = data["variable"]["limit"]*data["variable"]["witness"][j]
            angle = 2*np.arcsin(k/6)
            f = q.T @ u
            cov = np.eye(2)+x/(3*angle)*(f @ f.T)
            threshold += (y*np.linalg.solve(cov, y)).sum()
            if j == 3:
                by_run[key] = (y*y).sum()
            # Direct covariance matrices, with a second propagation of
            # pointer kicks by injecting one offset at a time.
            full = design(k, a, len(signs))
            v = np.zeros((len(full), len(full)))
            p = np.zeros(len(full))
            r = np.zeros(len(full))
            for t in range(0, len(full), 3):
                v[t] = p/sqrt(3)
                r[t] += sqrt(3)
                v[t+1] = r*k/sqrt(3*a)
                p[t+1] -= k*sqrt(3/a)
                p -= r*k*k/3
                v[t+2] = p/sqrt(3)
                r[t+2] += sqrt(3)
                r += p/3
            delta = 3*full @ full.T+v @ v.T/4
            norm += np.sum(delta**2)*len(y[0])
            variance += 3*a/k**2*np.diag(delta)[1::3]*(paths[:, :, band]**2).sum((1,2))
        cost = result["cost"][key]
        assert norm == pytest.approx(cost["squared"])
        assert 5/12*np.sqrt(variance).sum() == pytest.approx(cost["coupling"])
    np.testing.assert_allclose(own, data["native"], atol=1.e-6, rtol=0.)
    assert threshold == pytest.approx(chi2.ppf(.025, 128))
    assert len(by_run) == 4 and sum(by_run.values()) == pytest.approx(own[-1])


def test_cover(result):
    weights = np.array([a["precision"] for a in result["bands"].values()])
    weights /= weights.sum()
    lower = result["lower"]
    vertices = ac.vertices(weights, lower)
    assert np.max(abs(vertices @ weights-lower)) < 1.e-12
    assert np.all((vertices >= 0) & (vertices <= 1))
    # Compare supports of the computed section to linear optimization.
    for direction in product((-.2, .7), repeat=4):
        fit = linprog(direction, A_eq=weights[None], b_eq=[lower], bounds=(0, 1))
        assert fit.success and abs(fit.fun-min(vertices @ direction)) < 1.e-10
    for b in vertices:
        assert np.count_nonzero((b > 0) & (b < 1)) == 1
    with pytest.raises(ValueError):
        ac.vertices(weights, 0.)


def overlap(c, gain, action, pulse):
    # Direct position wavefunctions for X=x, P=-6i epsilon d/dx.
    # Displace the argument and integrate by Gauss-Hermite quadrature.
    x, w = np.polynomial.hermite.hermgauss(48)
    h = 1/3
    k2 = 18*(1-c)
    matrix = np.array([[1-h*h*k2, h], [-h*k2, 1.]])
    offsets = [.004, -.003, .001]
    def branch(y):
        value = x.copy()
        z = np.ones(len(x), complex)
        for t, coefficient in [(2, 1), (1, -2*gain), (0, 1)]:
            alpha, beta = np.linalg.matrix_power(matrix, t)[0]
            s = y*pulse*coefficient
            delta = 6*action*s*beta
            z *= np.exp(1j*s*(alpha*(value+delta/2)+offsets[t]))
            value += delta
        return z*np.exp((x*x-value*value)/2)
    return w @ (branch(1/3)*branch(-1/2).conj())/sqrt(pi)


def test_pulses(result):
    c = cos(result["bands"]["L2_1"]["angle"])
    # The reference sees two ordinary writes, including the free triplet.
    a = clock.AXIS[0, 0]
    ref = (a+(1-a)*np.exp(-2j*clock.LOW))*np.exp(2j*clock.LOW*clock.RHO)
    for gain, action in product((c-.004, c, c+.004), (0., 1/6144, 1/120000)):
        arms = np.array([ref*overlap(c, gain, action, sign*pc.STRENGTH) for sign in (0, 1, -1)])
        d = pc.rotation(c, action, gain)
        characteristic = arms[1]/ref*np.exp(-1j*d)
        assert abs(characteristic) < 1+1.e-12
        if gain == c:
            assert abs(abs(characteristic)-1) < 1.e-11
        predicted = pc.forecast(c, action, ref, characteristic/max(1., abs(characteristic)), gain)
        np.testing.assert_allclose(predicted, arms, rtol=0., atol=1.e-11)
        plus = (1+abs(ref)**2)/4+(arms[:, None]*np.exp(1j*pc.ANGLES)).real/2
        score = pc.readout(plus)
        assert abs(score-abs(ref)**4*abs(characteristic)**2*sin(2*d)) < 1.e-11
        if gain == c and action == 1/6144:
            assert score > .55
        if action == 0:
            assert abs(score) < 1.e-11
    with pytest.raises(ValueError):
        pc.readout(np.ones((4, 3)))


def test_design(monkeypatch, result):
    monkeypatch.setattr(ac, "report", lambda: result)
    d = pc.decision()
    assert d["sample_error"] < .175
    assert d["fast"]+d["sample_error"] < pc.THRESHOLD
    assert d["reference_floor"]-d["sample_error"] > pc.THRESHOLD
    assert 3500 < d["ceiling"] < 3600 and d["delay"] > .05
    assert 24*exp(-pc.TRIALS*(d["sample_error"]/8)**2) == pytest.approx(.01)
