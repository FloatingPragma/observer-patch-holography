"""Check the transfer witness against a physical channel and classical controls."""

import numpy as np
import pytest

from .witness import TRIALS, bases, predict, read


def test_complementary_projectors_and_schmidt_boundary():
    a, b = bases()
    np.testing.assert_allclose(abs(a.T @ b)**2, 1/8)

    def agreement(v):
        x = np.column_stack([np.kron(col.conj(), col) for col in v.T])
        return x @ x.T

    p, q = agreement(a), agreement(b)
    bell = np.eye(8).ravel()/np.sqrt(8)
    np.testing.assert_allclose(p @ q, np.outer(bell, bell), atol=1e-14)
    # A projection onto seven labels saturates the null. It sometimes fails.
    seven = np.diag([1.]*7+[0.]).ravel()/np.sqrt(8)
    assert seven @ (p+q) @ seven == pytest.approx((1+7/8)*(seven @ seven))
    # A measure and prepare channel preserves every label in the first basis.
    assert not read(64+8, 56, 0)["excludes_schmidt_number_at_most_seven"]


def test_loss_and_unresolved_trials_are_counted():
    assert read(90000, 3000, TRIALS-93000)["excludes_schmidt_number_at_most_seven"]
    assert not read(900, 30, TRIALS-930)["excludes_schmidt_number_at_most_seven"]
    assert not read(0, 0, TRIALS)["excludes_schmidt_number_at_most_seven"]
    assert predict(.28, .96)["detect_with_probability_at_least"] == .99
    assert predict(.28, .90)["detect_with_probability_at_least"] is None
    with pytest.raises(ValueError):
        read(3, -1, 0)
    with pytest.raises(ValueError):
        read(0, 0, 0)
