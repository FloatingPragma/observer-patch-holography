"""Check the tradeoff directly on states and against a dual matrix certificate."""

import json
from math import isclose, sqrt

import numpy as np
import pytest

from . import memory, read, witness


def directions():
    # Use the z axis toward the ring for both acute and obtuse comparisons.
    a = sqrt((1+memory.G)/2)
    b = sqrt((1-memory.G)/2)
    return np.array([[a, b*np.exp(2j*np.pi*j/5)] for j in range(5)])


@pytest.mark.parametrize("c", [0., .01, .25, .6, .9, .99, .99999, 1.])
def test_sharp_guess_and_repeat_probabilities(c):
    states = directions()
    ops = np.array(list(memory.instrument(c)))
    np.testing.assert_allclose(sum(k.conj().T@k for k in ops), np.eye(2), atol=1e-14)
    guess = sum(np.linalg.norm(k@v)**2 for v, k in zip(states, ops, strict=True))/5
    repeat = sum(abs(np.vdot(v, k@v))**2 for v in states for k in ops)/5
    g, f = memory.boundary(c)
    assert isclose(guess, g, abs_tol=1e-14)
    assert isclose(repeat, f, abs_tol=1e-14)
    assert isclose(memory.best_guess(1-f), g, abs_tol=1e-12)


@pytest.mark.parametrize("c", [.01, .3, .5, .9, .9999])
def test_upper_bound_from_positive_matrices(c):
    # Independent upper bound for guess + weight * repeat. Each instrument has
    # positive Choi matrices whose sum has output partial trace equal to I.
    states = directions()
    rho = [np.outer(v, v.conj()) for v in states]
    score = sum(np.kron(r.T, r) for r in rho)/5
    slope = .2 + (.2-.4*c)/sqrt(9 + 4*c - 4*c*c)
    weight = 2*memory.G*c/(5*sqrt(1-c*c)*slope)
    rewards = [np.kron(r.T, np.eye(2))/5 + weight*score for r in rho]
    # Recover a diagonal dual candidate from the first proposed maximizer.
    v = np.asarray(next(memory.instrument(c))).T.ravel()
    y = ((rewards[0]@v)/v).real[::2]
    for reward in rewards:
        slack = np.kron(np.diag(y), np.eye(2)) - reward
        assert np.linalg.eigvalsh(slack).min() >= -1e-11
    guess, repeat = memory.boundary(c)
    assert abs(sum(y) - (guess + weight*repeat)) < 1e-11

def test_observed_error_budgets():
    data = json.loads((read.HERE/"repeat.json").read_text())
    for (n, deficit, _, _), upper in zip(witness.limits(data), (.20729, .21183), strict=True):
        error = 2*deficit/5
        assert isclose(error, 1-40**(-1/n))
        assert upper-.00001 < memory.best_guess(error) < upper
    assert memory.best_guess(0) == .2
    assert memory.best_guess(1) == memory.best_guess(.2)
