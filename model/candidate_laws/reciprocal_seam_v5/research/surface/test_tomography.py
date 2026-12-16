"""Check invisibility, a stationary ambiguity and the held receiver records."""

from math import sqrt

import numpy as np
import pytest

from ... import dynamics as law
from . import hidden, leaves, tomography


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_one_order_sees_every_lower_but_ties_two_ensembles(level):
    result = hidden.challenge(level)
    assert result["window"] == 10
    assert result["floor"] > .00051
    assert result["hit"] > .06
    assert result["minimum_sum"] > .94
    assert result["nullity"] >= 10
    assert result["gap"] > .19
    assert result["reversed"][1] > .09


def test_bound_and_ordered_contact_blocks():
    for tag in (1, 5):
        t = leaves.calibration(tag)
        assert (1+sqrt(1-t))/sqrt(t) < 121/50
    for level in range(1, 5):
        edges = tomography.ballots(level)
        for setting in (edges, edges[::-1]):
            sector, names = tomography.setup(setting)
            order, step, receivers = hidden.layers(sector)
            assert set(receivers) == set(names)
            for i, vector in enumerate(np.eye(len(order))):
                assert np.max(abs(step[:, i]-sector.evolve(len(sector.layers), vector))) < 2e-11


@pytest.mark.parametrize("level,entries,dim", [(1, 1728, 441), (2, 1344, 361),
                                                (3, 1728, 441), (4, 1152, 289)])
def test_certified_two_order_inverse(level, entries, dim):
    size, floor, cases = tomography.experiment(level)
    assert size == (entries, dim)
    assert .04 < floor < .1
    for case in cases:
        assert case["error"] < .00002 < case["radius"] < .0028
        assert case["held"] < .000004


def test_coherence_sensitive_terminal():
    edges = leaves.guide(1)
    sector, _ = tomography.setup(edges)
    n = len(sector.owners)
    trial = 1j**np.arange(n)/sqrt(n)
    same_density = tomography.rates(edges, trial)
    reversed_phase = tomography.rates(edges, trial.conj())
    assert np.max(abs(same_density-reversed_phase)) > .02
    # Reading the label after the primary removes the phase dependence.
    for sample in (trial, trial.conj()):
        positions = [word.index(5) for word in sector.words]
        measured = law.distribution(hidden.cohort(sector, sample[positions]))
        assert max(abs(p-1/n) for p in measured.values()) < 1e-14
