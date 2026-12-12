"""Use exact mixed-state moments and rational remainder bounds, without pulse fitting."""
import json
from math import factorial, sqrt
from pathlib import Path

from sympy import Matrix, Rational as R, diag, eye, oo, trace, zeros


def test_bound_and_inversion():
    records = json.loads(Path(__file__).with_name('readings.json').read_bytes())
    assert records['restEnergy'] is None
    assert len(records['cases']) == 5
    for g, scale, second in [(0, R(10,31), -R(53,248)), (8, R(74,1183), -R(36373,9464))]:
        h = Matrix([[2,-2,0],[-2,5,-2],[0,-2,4]])/4 + diag(g,2*g,g)
        basis = [eye(3), h, h*h]
        gram = Matrix(3,3,lambda i,j:trace(basis[i]*basis[j]))
        alpha = gram.inv()*Matrix([m[0,0] for m in basis])
        rho = sum((m*a for m,a in zip(basis,alpha,strict=True)), zeros(3))
        x = diag(-1,0,1)
        # Factor i out of V and the pulse derivative. Odd powers vanish by transpose.
        j = h*x-x*h
        r = x*rho-rho*x
        assert trace(-j*r) == scale
        assert trace((h*j-j*h)*r) == 0
        assert trace((h*h*j-2*h*j*h+j*h*h)*r) == second
        assert j.norm() <= 1
        assert (h-(1+R(g,2)*3)*eye(3)).norm(oo) <= R(5,4)+R(g,2)
        for case in records['cases']:
            if case['load'] != g:
                continue
            t = R(case['exposure_thirds'],3)
            # Integral Taylor remainder. Adjoint evolution preserves operator norm.
            degree = 50
            remainder = 2*((R(5,2)+g)*t)**(degree+1)/factorial(degree+1)
            assert remainder < R(1,10**17)
            approx, term = R(0), j
            for k in range(degree+1):
                if k%2 == 0:
                    approx += (-1)**(k//2+1)*trace(term*r)
                term = (h*term-term*h)*t/(k+1)
            assert abs(R(str(case['inferred_slope'])) - approx) + remainder < R(1,10**9)
            assert abs(float(scale)-case['initial_curvature']) < 1e-9
            v = {int(key): sum(val['quadratures'])-(1+val['middle'])/2
                 for key,val in case['counts_as_probabilities'].items()}
            signed = (3*(v[2]-v[-2])-(v[4]-v[-4]))/(2*sqrt(3))
            assert abs(signed-float(approx)) < 1e-9
            if t:
                assert abs(approx-scale) > R(11,1000)
