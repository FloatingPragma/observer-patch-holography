"""Check the cost choice, controller account and finite preparation errors."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from ..reader import Band
from .experiment import REFERENCE_STEP
from .law import LABELS, Law
from .prepare import agree, atomic_minimum, gate_bound, leakage, ramp, reset
from .selection import Transport


def test_atomic_comparison_without_a_supplied_magnitude_or_sign():
    assert atomic_minimum(Law()) == (2, -48)
    assert atomic_minimum(Law(cost=8)) == (3, -72)
    with pytest.raises(ValueError, match="atomic minima"):
        atomic_minimum(Law(cost=60))
    # Every counter value and all 16 local density words on each component.
    words = np.array(list(product([0, 1], repeat=4)))
    q = np.tile(LABELS, len(words))
    initial = np.broadcast_to(np.repeat(words, len(LABELS), axis=0)[:, None, :],
                              (len(q), 5, 4))
    for root in (0, len(q)-1):
        output = reset(Law(), root, q, initial)
        assert np.sign(output.label) == np.sign(q[root])
        assert output.load_work == -96 * len(q)
        assert np.array_equal(output.outgoing.sum(axis=2) + output.deposited,
                              initial.sum(axis=2))
        assert np.all(output.outgoing[:, :, :2] == (output.label < 0))
        assert np.all(output.outgoing[:, :, 2:] == (output.label > 0))
        repeat = reset(Law(), root, np.full_like(q, output.label), output.outgoing)
        assert repeat.load_work == 0 and not repeat.deposited.any()


def test_no_consensus_on_disconnected_components_or_equal_ballots():
    g = dict(n=4, nb=np.array([[1], [0], [3], [2]]), ballot=np.arange(4))
    with pytest.raises(ValueError, match="common ballot"):
        agree(g)
    with pytest.raises(ValueError, match="tie"):
        agree(dict(g, ballot=np.zeros(4)))


@pytest.mark.parametrize("mass", [-12, 8])
def test_ramp_and_bound_against_direct_rotation(mass):
    for line in (-8.7, -0.5, 0, 1, 8.7):
        x = np.array([[0, 1], [1, 0]])
        z = np.diag([1, -1])
        direct = np.array([1., -np.sign(mass)]) / np.sqrt(2)
        for j in range(1, 51):
            direct = expm(-1j*REFERENCE_STEP * (mass*x + line*z*j/50)) @ direct
        observed = ramp(mass, line, REFERENCE_STEP, 50)
        np.testing.assert_allclose(observed, direct, atol=1e-12)
        top = np.linalg.eigh(mass*x + line*z)[1][:, 1]
        assert abs(leakage(mass, line, observed) - abs(top @ direct)**2) < 1e-12

    info = Transport(1, 0., 81., 81.)
    kinetic = np.linspace(-9, 9, 513)
    for gates in (1, 7, 64, 256):
        error = gate_bound(info, mass, 1, Band(0.08, 0.1), gates)
        for step in (0.08, 0.09, 0.1):
            levels = ramp(mass, kinetic, step, gates)
            assert max(leakage(mass, kinetic, levels)) <= error.projector**2
    with pytest.raises(ValueError, match="rising arc"):
        gate_bound(info, mass, 1, Band(0.10, 0.20), 256)
