"""Independent finite linear program, plus a direct check on each public axis."""
from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.optimize import linprog

from .. import law
from . import feedback


def test_independent_optimization():
    # Allow every distribution on all six lines at each of the 12 inputs,
    # even without covariance. Enforce the moment equations at both ends
    # of the family of uniform-line ensembles with mean u/3.
    u = law.V[0]
    v = law.V
    questions = v[law.AXES]
    turned = (cos(pi/5)*v+sin(pi/5)*np.cross(v, u)
              + (1-cos(pi/5))*(v@u)[:, None]*u)
    predictions = turned@questions.T
    z = v@u
    identity = np.eye(72).reshape((12, 6, 72))
    rows = list(identity.sum(axis=1))
    targets = [1.]*12
    for a in ((1/3-5/(6*sqrt(5))), 1/6):
        prior = np.where(abs(z) > .99, (1/6+np.sign(z)*a)/2,
                         (5/6+np.sign(z)*(1/3-a)*sqrt(5))/10)
        assert np.min(prior) > -1e-12
        assert np.allclose(prior@v, u/3)
        rows.extend(np.einsum("i,ijk->jk", prior, identity))
        targets.extend([1/6]*6)
        rows.extend(np.einsum("i,ij,jl,ijk->lk", prior, predictions, questions, identity))
        targets.extend(u/3)
    fit = linprog(np.r_[np.zeros(72), -1],
                  A_ub=np.c_[-np.eye(72), np.ones(72)], b_ub=np.zeros(72),
                  A_eq=np.c_[rows, np.zeros(len(rows))], b_eq=targets, method="highs")
    assert fit.success
    assert abs(-fit.fun-feedback.FLOOR) < 1e-10


def test_policy_and_contraction():
    for u in law.PORTS:
        v = law.V
        choices = feedback.policy(u)
        assert choices.min() >= feedback.FLOOR-1e-12
        assert np.linalg.matrix_rank(choices) == 6
        assert np.allclose(choices.sum(axis=1), 1)
        channel = feedback.transition(u, choices)
        ordinary = feedback.transition(u, np.full((12, 6), 1/6))
        pop = (1+v@v[u])/12
        assert np.allclose(pop@ordinary@v, v[u]/9)
        for _ in range(32):
            assert np.allclose(pop@choices, 1/6)
            pop = pop@channel
            assert np.allclose(pop@v, v[u]/3)
        overlap = min(np.minimum(channel[i], channel[j]).sum()
                      for i, j in product(law.PORTS, repeat=2))
        assert overlap >= 6*feedback.FLOOR*(1-1/sqrt(3))
        assert overlap > .05
