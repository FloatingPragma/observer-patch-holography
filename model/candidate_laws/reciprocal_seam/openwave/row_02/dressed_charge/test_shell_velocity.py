"""Check the paired speed test, its sensitivity and the interior calculation."""

from math import atan2, cos, hypot, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm
from sympy import Rational, diff, simplify, symbols

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    recoil_clock, shell_velocity as test,
)


def test_counts_and_control():
    result = test.run()
    assert result['settings'] == 48 and result['accepted_per_setting'] == 2**34
    actual, half = result['results']
    assert all(r['excludes_common_shell'] for r in (actual, half))
    assert actual['margins']['energy_rise'] > .36122
    assert actual['margins']['speed_fall'] > .32842
    # Decode the four simulated bank counts at each stronger setting independently.
    for row, (x, y, before, after) in zip(actual['readings'][1:], (
            (10732689116, 271498661, 8567445456, 9477718583),
            (2241294095, 2803584010, 8577084955, 9138940057)), strict=True):
        n = result['accepted_per_setting']
        k, v = -atan2(2*y-n, 2*x-n)/3, (after-before)*66/(4*n)
        assert abs(row['kinetic']-k) < 1e-8 and abs(row['velocity']-v) < 1e-8
    # A planted common shell and a tie cannot trigger the rejection rule.
    control = [dict(kinetic=r['kinetic'], velocity=sqrt(1-(1+24*r['kinetic'])**-2))
               for r in actual['readings'][1:]]
    assert test.reversed_order(*control)['speed_fall'] < 0
    assert min(test.reversed_order(control[0], control[0]).values()) < 0
    with pytest.raises(ValueError):
        test.reversed_order(dict(kinetic=0.), control[0])


@pytest.mark.parametrize('gain', (1., .5))
def test_finite_current_and_return(gain):
    j = np.arange(66)
    coupling = np.eye(66, k=1)+np.eye(66, k=-1)
    matrix = np.diag((-1.)**j/24)+gain*(np.diag(coupling.sum(axis=1))-coupling)/2
    phase, bank = (expm(-1j*t*matrix) for t in (3, 4))
    for n in (1, 9, 18):
        q = n/18
        g = gain*sin(q)
        energy = hypot(g, 1/24)
        assert sin(3*energy)**2*g/energy > .0124
        ray = np.array([energy+1/24, g])
        start = (1j)**j*np.exp(1j*q*j)*ray[j%2]/(sqrt(33)*np.linalg.norm(ray))
        v = 66/4*(np.linalg.norm((bank@start)[33:])**2-np.linalg.norm(start[33:])**2)
        phase_ratio = np.vdot(start[32:34], (phase@start)[32:34])*33*np.exp(3j*(gain+1/24))
        k = -np.angle(phase_ratio)/3
        assert abs(k-(energy-1/24)) < 1e-11
        assert abs(v-gain*g*cos(q)/energy) < 1e-11
        estimate = recoil_clock.reading(n, False, gain, recoil_clock.Meter())
        np.testing.assert_allclose(estimate, (k, v), atol=1e-11, rtol=0)


def test_intersections_and_small_increment():
    k, m, j, r, u = symbols('k m j r u', positive=True)
    x = k*(2*m+k)
    guide = (j**2-x)*x/(k+m)**2
    shell = u*(1-r**2/(k+r)**2)
    h = guide-shell
    assert h.subs(k, 0) == 0
    scaled = (k+m)**3*diff(h, k)/2
    assert simplify(diff(scaled, k)/(k+m)**2 + 4*(k+m) + 3*u*r**2*(r-m)/(k+r)**4) == 0
    a, b, c = test.expansion(m, j)['guide']
    assert simplify((guide-a*k-b*k**2-c*k**3).series(k, 0, 4).removeO()) == 0
    delta = test.expansion(m, j)
    fitted = shell.subs({r: delta['rest'], u: delta['speed_squared']})
    assert simplify((guide-fitted-delta['cubic_difference']*k**3).series(k, 0, 4).removeO()) == 0
    assert simplify(delta['cubic_difference']+20/(3*m)+64*m/(9*j**2)) == 0
    assert test.expansion(Rational(1, 24), 1)['rest'] == Rational(18, 433)
