"""Compare the stopped-copy work signals with dense evolution and the field bill."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ...runner import check
from . import work


def test_replay_and_controls():
    receipt = json.loads(Path(work.__file__).with_suffix(".json").read_bytes())
    result = work.read()
    check(result, receipt)
    raw = work.TARGET.read_bytes()
    assert sha256(raw).hexdigest() == result["reference"]
    arms = json.loads(raw)["arms"]
    for step, row in enumerate(result["visits"]):
        for name, local in row.items():
            total = arms[name][step]["residual"]
            assert abs(local["outgoing"] - local["incoming"] - total) < 5e-9
    first, second, third, fourth = result["visits"]
    for row in first, second:
        assert abs(row["strict"]["change"] - row["erased"]["change"]) < 5e-9
    assert third["strict"]["change"] - third["erased"]["change"] > 0.0025
    # Multiplying the separately measured means reverses the third strict sign.
    assert third["strict"]["change"] < -0.00068
    assert third["strict"]["product"] > 0.000036
    assert fourth["strict"]["change"] > 0.00042


@pytest.mark.parametrize("direction", [1, -1])
def test_two_outcomes_on_noncommuting_fields(direction):
    """Integrate actual projective branches without the current or acceleration series."""
    rng = np.random.default_rng(12345)

    def observable():
        a = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
        return 0.08 * (a + a.conj().T)

    detuning, magnetic = observable(), observable()
    assert np.linalg.norm(detuning @ magnetic - magnetic @ detuning) > 0.1
    v = rng.normal(size=(10, 3)) + 1j * rng.normal(size=(10, 3))
    v /= np.linalg.norm(v, axis=0)
    tip = np.kron(np.eye(5), np.diag([0.0, 1.0]))
    field = np.kron(magnetic, np.eye(2))
    h = 2 * np.kron(detuning, np.diag([0.0, 1.0]))
    h += work.G * np.kron(np.eye(5), [[1, -1], [-1, 1]])

    def mean(state):
        # Unnormalised branches include the probability of the recorded outcome.
        return (state.conj() * (field @ state)).sum(axis=0).real

    def branches(u, undo):
        rotated = u @ v
        hit = tip @ rotated
        miss = rotated - hit
        if undo:
            hit, miss = u.conj().T @ hit, u.conj().T @ miss
        return (mean(v) + mean(hit) - mean(miss)) / 2

    baseline = branches(np.eye(10), True)
    integrated = np.zeros_like(h)
    measured, no_undo = np.zeros((2, v.shape[1]))
    for node, weight in zip(*np.polynomial.legendre.leggauss(32), strict=True):
        u = expm(-1j * direction * (1 + node) * h / 2)
        factor = direction * weight / 2
        integrated += factor * (u.conj().T @ tip @ u - tip)
        measured += factor * (branches(u, True) - baseline)
        no_undo += factor * (branches(u, False) - baseline)
    joint, shift, marginal = work.end(
        v.reshape(5, 2, 3), csr_matrix(detuning), csr_matrix(magnetic), direction
    )
    sym = (field @ integrated + integrated @ field) / 2
    exact = np.diag(v.conj().T @ sym @ v).real
    np.testing.assert_allclose(joint, exact, atol=2e-13, rtol=0)
    np.testing.assert_allclose(measured, exact, atol=2e-13, rtol=0)
    np.testing.assert_allclose(marginal, mean(v), atol=2e-13, rtol=0)
    np.testing.assert_allclose(
        shift, np.diag(v.conj().T @ integrated @ v).real, atol=2e-13, rtol=0
    )
    assert np.max(abs(no_undo - measured)) > 0.001
