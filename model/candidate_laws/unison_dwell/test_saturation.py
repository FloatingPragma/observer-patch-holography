from fractions import Fraction as Q
from itertools import product

import numpy as np
import sympy as sp

from ..chime import sphere
from ..unison.round_screen import geometry, law
from . import counter, saturation


def test_exact_bounds():
    assert min(saturation.bernstein_bounds()) == Q(183, 1280)
    precision, busy = saturation.busy_bound()
    assert precision < Q(312, 1000)
    assert busy > Q(17, 100)
    cost, reward, speed = saturation.renewal_bounds()
    assert cost < Q(128, 100) and reward > Q(1378, 1000)
    assert speed > Q(37, 1000)
    assert 56 * Q(37, 1000) > Q(204, 100)
    # The same finite estimate would fail for a much weaker busy guarantee.
    assert saturation.renewal_bounds(Q(1, 10))[2] < 0


def test_prediction_against_joint_gaussian():
    # Direct linear coefficients of the 5 rates on 9 independent recoil inputs.
    assert law.S == law.H == 1/3
    num, den = saturation.prediction()
    for k, d in product((0, sp.Rational(1, 10), 5, 17, 25),
                        (sp.Rational(1, 2), sp.Rational(3, 4), sp.S.One)):
        loads = sp.zeros(5, 9)
        basis = sp.eye(9)
        x = p = sp.zeros(1, 9)
        for j in range(5):
            p += basis[2*j, :]
            loads[j, :] = p
            if j < 4:
                x += d*p/3 + basis[2*j+1, :]
                p -= d*k*x/3
        recoil = sp.diag(*([k, 1]*4+[k])) / 6
        cov = loads * recoil * loads.T
        cov += sp.diag(3, 3, 3, 3, 0)/2
        expected = cov.det() / cov[:4, :4].det()
        assert num.eval((k, d)) == den.eval((k, d)) * expected


def test_backward_path_lower_bound_with_real_counter_clipping():
    c = geometry.chart(sphere.sphere(0))
    cap = counter.capacity(c)
    # A path may stay for a busy gain or spend a unit moving backwards.
    # Different counter sites can also be supported by other incoming paths.
    a, b = c.edges[0]
    for gains in product((-1, 1), repeat=8):
        i = a
        backward = []
        for gain in gains:
            bits = np.zeros(len(c.area), dtype=int)
            if gain == 1:
                bits[i] = 1
            else:
                i = b if i == a else a
            backward.append(bits)
        q = np.zeros(len(c.area), dtype=int)
        for bits in reversed(backward):
            q = counter.step(c, q, bits)
        partial = np.cumsum((0,)+gains)
        assert q[a] >= min(partial[-1], cap + partial.min())
