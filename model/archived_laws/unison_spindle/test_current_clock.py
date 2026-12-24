"""Direct matrix and independent numerical tests of the common current proposal."""
from math import pi

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import eigvalsh, toeplitz
from scipy.stats import chi2
from scipy.optimize import minimize_scalar

from . import current_clock as cc, thermal


def transfer(k, n):
    """Evolve two initial perturbations through the actual linear oscillator step."""
    matrix = np.eye(2)
    rows = []
    for _ in range(n):
        momentum = matrix[1].copy()
        matrix[1] -= k*k/3*matrix[0]
        rows.append(matrix[1]-momentum)
        matrix[0] += matrix[1]/3
    return np.array(rows)


@pytest.mark.parametrize("key", cc.cf.bookings())
def test_compatibility(key):
    d = cc.boundary.read(key, cc.cf.bookings()[key])
    n = len(d["j"])
    j = np.array([[0., 1.], [-1., 0.]])
    for k in d["k"][[0, 3]]:
        u = cc.plane(k, n)
        actual = transfer(k, n)
        omega = 6*actual @ j @ actual.T
        np.testing.assert_allclose(omega, u @ j @ u.T, atol=1.e-12)
        np.testing.assert_allclose(actual @ thermal.field.quiet(k) @ actual.T,
                                   .5*u @ u.T, atol=1.e-12)
        for rate in (0., cc.boundary.CURVATURE["hand"]):
            c = toeplitz(cc.nc.correlations(rate, n))
            sharp = cc.cost(u, c)
            assert eigvalsh(1j*omega, c)[-1] == pytest.approx(sharp)
            assert eigvalsh(.999*sharp*c+1j*omega)[0] < -1.e-5
            r, a = cc.split(u, c)
            np.testing.assert_allclose(r+a, c, atol=1.e-13)
            assert np.linalg.matrix_rank(r, tol=1.e-8) == 2
            assert eigvalsh(sharp*r+.5j*omega)[0] > -1.e-10
            assert eigvalsh(sharp*a-.5j*omega)[0] > -1.e-10
            assert eigvalsh(c)[0] >= cc.RATIO*eigvalsh(c)[-1]


def test_correlated_control():
    key = "L2-6093"
    d = cc.boundary.read(key, cc.cf.bookings()[key])
    k = d["k"][3]
    n = len(d["j"])
    u = cc.plane(k, n)
    theta = 2*np.arcsin(k/6)
    for rate in [cc.boundary.CURVATURE["hand"], 200.]:
        c = toeplitz(cc.nc.correlations(rate, n, order=128))
        z = pi*theta/rate
        limits = cc.correlated(u, c, theta, rate)
        # Work in the two original oscillator coordinates with opposite commutators.
        j = np.array([[0., 1.], [-1., 0.]])
        comm = np.kron(np.diag([1., -1.]), j)
        a = np.cosh(z)
        pair = np.kron(np.array([[a, -1.], [-1., a]]), np.eye(2))/(2*np.sinh(z))
        assert np.min(eigvalsh(pair+.5j*comm)) > -1.e-10
        read = np.column_stack([u, u])
        np.testing.assert_allclose(read @ comm @ read.T, 0, atol=1.e-13)
        quiet = read @ pair @ read.T
        assert eigvalsh(limits["sufficient"]*c-quiet)[0] > -1.e-10
        lower = eigvalsh(u @ u.T, c)[-1]/(4*pair[0, 0])
        assert limits["necessary"] == pytest.approx(lower)
        slack = eigvalsh(c/(16*pi*pi)-quiet)[0]
        assert (slack > 0) == (rate == 200.)
        # Integrate the singularity-subtracted diagonal separately at high rate.
        def correction(s):
            b = .7*(1-s)**5*(1+5*s+9*s*s+5*s**3+s**4)
            x = s*rate/2
            return 2*b/s**2*(1-(x/np.sinh(x))**2)
        assert abs(49/8+quad(correction, 0., 1.)[0]-c[0, 0]) < 1.e-8


def test_full_limit():
    result = cc.report()
    a = result["results"]
    assert a["flat"]["minimum_ratio"] == pytest.approx(8.333346)
    assert a["hand"]["minimum_ratio"] == pytest.approx(6.953239)
    assert a["white"]["minimum_ratio"] == pytest.approx(14.266985)
    assert [a[t]["unit_gain_minimum_power"] for t in ("flat","hand","white")] == [127, 123, 43]
    # Check the uniform noise limit on cumulative readings, with no eigenvectors.
    value = a["white"]["noise_upper"]
    stat = 0.
    for key, pin in cc.cf.bookings().items():
        d = cc.boundary.read(key, pin)
        y, v = cc.nc.pair(d)
        l = np.tri(len(y))
        r = y-l @ (d["j"]-d["loop"])
        for i, col in enumerate(r.T):
            b = d["alpha"][i]*d["k"][i]**2/3
            cov = np.diag(v)+(value+b)*(l @ l.T)
            stat += col @ np.linalg.solve(cov, col)
    assert abs(chi2.cdf(stat, 3360)-.025) < 1.e-8
    test = result["delivery"]
    assert test["length"] == 165 and test["norm"] > 38.53
    assert 0 < test["delivery_limit"] < .000116
    assert 4.25 < test["independent_minimum"] < 4.26
    assert 2.12 < test["correlated_minimum"] < 2.13
    assert test["correlated_minimum"] > 1 > result["scales"]["radial"] > result["scales"]["bulk"]

    bulk, radial = result["transfer"]["bulk"], result["transfer"]["radial"]
    assert bulk["observed"] == pytest.approx(1.1521074)
    assert bulk["attenuated"]["upper"] == pytest.approx(.228127)
    assert bulk["uncapped"]["tail"] < 1.e-7
    assert radial["uncapped"]["tail"] == pytest.approx(.03007674)
    assert radial["attenuated"]["upper"] == pytest.approx(.6492825)
    assert .0024 < radial["attenuated"]["tail"] < .00241


def test_dual():
    # Bound the linear score independently by pricing the squared norm.
    for w in [np.array([.5, 0., 2., 1.]), np.arange(1., 166.)/166]:
        for cap in [.1, 1., 1.55, 3., 12., 20.]:
            def objective(price):
                x = np.minimum(w/(2*price), 1.)
                return price*cap**2+float(w @ x-price*(x @ x))
            # At the upper price the unconstrained optimum uses half the radius.
            high = np.linalg.norm(w)/cap
            answer = minimize_scalar(objective, bounds=(0., high), method="bounded",
                                     options=dict(xatol=1.e-14))
            assert answer.success
            assert abs(cc.capped(w, cap)-answer.fun) < 1.e-8
    assert cc.capped(np.zeros(4), 2.) == 0.
    assert cc.capped(np.ones(4), 0.) == 0.


def test_guard():
    with pytest.raises(ValueError):
        cc.plane(0., 100)
    with pytest.raises(ValueError):
        cc.plane(1., 1)
