"""Independent two-port quantum and one-mark propagation checks."""

from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.travelling_hand import (
    __main__ as hand,
)
from model.experiments.mamenas_visser_formation.reference import operators


def test_full_seam_service_and_location_with_unknown_complex_stock():
    rng = np.random.default_rng(717)
    src = rng.normal(size=3) + 1j * rng.normal(size=3)
    src /= np.linalg.norm(src)
    blank = rng.normal(size=3) + 1j * rng.normal(size=3)
    blank /= np.linalg.norm(blank)
    first = np.r_[np.zeros(3), src]
    quiet = np.r_[blank, np.zeros(3)]
    rho = np.outer(src, src.conj())
    rotations, calibrated = hand.rotations()
    np.testing.assert_allclose(rotations, calibrated, atol=1e-14)
    for e, r in zip(hand.EDGES, rotations, strict=True):
        expected = (rho + r @ rho @ r.T) / 4
        for initial in (np.outer(first, quiet), np.outer(quiet, first)):
            ends = np.zeros((2, 3, 3), complex)
            for sign in (-1, 1):
                tested = (initial + sign * initial.T) / 2
                ks = operators(*e, int(sign < 0))
                for i, j in product((0, 1), repeat=2):
                    branch = ks[i] @ tested @ ks[j].T
                    ends[0] += (branch @ branch.conj().T)[3:, 3:]
                    ends[1] += (branch.T @ branch.conj())[3:, 3:]
            np.testing.assert_allclose(ends[0], expected, atol=2e-14)
            np.testing.assert_allclose(ends[1], expected, atol=2e-14)


def test_offer_recursion_at_far_and_incident_sites():
    turns, _ = hand.rotations()
    rng = np.random.default_rng(813)
    state = rng.normal(size=(12, 3, 3)) + 1j * rng.normal(size=(12, 3, 3))
    state = state @ state.conj().transpose(0, 2, 1)
    state /= np.trace(state, axis1=1, axis2=2).sum()
    got = hand.one_offer(turns) @ state.ravel()
    tot = np.zeros_like(state)
    for (i, j), r in zip(hand.EDGES, turns, strict=True):
        after = state.copy()
        s = state[i] + state[j]
        after[i] = after[j] = (s + r @ s @ r.T) / 4
        tot += after / len(hand.EDGES)
    np.testing.assert_allclose(got.reshape(12, 3, 3), tot, atol=2e-14)
    assert abs(np.trace(tot, axis1=1, axis2=2).sum() - 1) < 1e-14


def test_parked_and_path_referenced_invariants():
    native, calibrated = hand.rotations()
    fixed = np.tile(np.eye(3), (len(hand.EDGES), 1, 1))
    fixed_op = hand.one_offer(fixed)
    prep = np.zeros((12, 3, 3), complex)
    v = np.array([1, 1j, 0]) / np.sqrt(2)
    prep[3] = np.outer(v, v.conj())
    after = (np.linalg.matrix_power(fixed_op, 60) @ prep.ravel()).reshape(12, 3, 3)
    np.testing.assert_allclose(after.sum(axis=0), prep.sum(axis=0), atol=2e-14)
    log = hand.traced_history(3, v, native, calibrated, np.random.default_rng(1885))
    assert log["maximum_reference_component_error"] < 3e-13
    previous = 3
    for _, k, sign, there in log["incident_records"]:
        assert previous in hand.EDGES[k] and there in hand.EDGES[k] and sign in (-1, 1)
        previous = there
    assert log["final"] == previous
