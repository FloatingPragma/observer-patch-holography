"""Independent exact dephasing and impulse tests, without selecting a level."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix, eye, trace

from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance import impulse


def test_average_and_readout():
    records = json.loads((Path(__file__).with_name('impulse.json')).read_bytes())
    assert records['restEnergy'] is None
    for entry, ratio in zip(records['preparations'], (10/31, 74/1183), strict=True):
        g = entry['load']
        h = Matrix([[2,-2,0],[-2,5,-2],[0,-2,4]])/4 + Matrix.diag(g,2*g,g)
        # Tridiagonal with nonzero neighbours. Its first basis vector is cyclic.
        basis = [eye(3),h,h**2]
        assert Matrix.hstack(*(v[:,0] for v in basis)).det() != 0
        moment = Matrix([v[0,0] for v in basis])
        gram = Matrix(3, 3, lambda i,j: trace(basis[i]*basis[j]))
        alpha = gram.inv()*moment
        rho = sum((a*v for a,v in zip(alpha,basis,strict=True)), eye(3)*0)
        assert rho*h == h*rho and trace(rho) == 1 and trace(h*rho) == h[0,0]
        assert float(rho[0,1]+rho[1,2]) == ratio
        for key, values in entry['arms'].items():
            for n, row in values['readings'].items():
                q = int(n)*pi/6
                strength = ratio if key == 'stationary' else 0.
                np.testing.assert_allclose(row['increment'], strength*(1-cos(q)), atol=1e-9, rtol=0)
                np.testing.assert_allclose(row['current'], strength*sin(q), atol=1e-9, rtol=0)
                if key == 'stationary':
                    population = [float(rho[i,i]) for i in range(3)]
                    np.testing.assert_allclose(row['occupied'], population, atol=1e-9, rtol=0)
                    for i in range(2):
                        avg = (population[i]+population[i+1])/2
                        term = float(rho[i,i+1])
                        assert abs(row['odd'][i]-(avg-term*cos(q))) < 1e-9
                        assert abs(row['plus_i'][i]-(avg+term*sin(q))) < 1e-9
        assert abs(entry['arms']['stationary']['contrast'] - (sqrt(3)/2-1)*ratio) < 1e-9


def test_impulse_composition_and_null():
    assert np.allclose(impulse.pulse(3) @ impulse.pulse(1), impulse.pulse(4))
    assert np.allclose(impulse.pulse(4) @ impulse.pulse(1), impulse.pulse(5))
    assert np.allclose(impulse.pulse(5) @ impulse.pulse(-5), np.eye(3))
    assert np.allclose(impulse.pulse(0), np.eye(3))


def test_positive_control():
    # A two-point signed momentum mixture with the same three pulse labels.
    def positive(n):
        return sum(w*sqrt(1+(p+n*pi/6)**2) for w,p in ((.6,-.5),(.4,.75)))
    assert positive(3)+positive(5)-2*positive(4) > .02


def test_first_steps():
    for r, cp in ((2, 1), (1, 3), (.1, .05)):
        def k(n):
            return sqrt(r*r + (cp*n)**2)-r
        est = impulse.point_fit(k(1), k(2))
        np.testing.assert_allclose([est['candidate'], est['third']], [r, k(3)], atol=1e-12)
    for p in impulse.acquire()['preparations']:
        fit = p['sharp_hypothesis']
        assert .02618 < fit['third']/fit['observed']-1 < .02619
