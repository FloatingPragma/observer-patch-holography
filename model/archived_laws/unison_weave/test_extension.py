import numpy as np
import pytest

from .extension import complete
from .extension_check import CELL_SEAMS, FACE, setup, validate


@pytest.fixture(scope='module')
def example():
    slopes, data = setup()
    answer, checks = complete(slopes, FACE, CELL_SEAMS)
    return slopes, data, answer, checks


def test_sign_probabilities_and_gram_preserving_control(example):
    slopes, data, answer, checks = example
    np.testing.assert_allclose(answer[list(FACE)], slopes, atol=1e-8)
    gram = -np.einsum('ijk,lkj->il', answer, answer)/10
    np.testing.assert_allclose(np.linalg.eigvalsh(gram), [.4]*5+[2]*6+[10], atol=1e-8)
    for entry in checks:
        z = np.exp(-2j*np.pi/5)
        h = (1+1/np.sqrt(5))/2
        q = (2*h*z+(1-h)*z*z)/(1+h)
        assert abs(complex(*entry['triplet']['q'])-q) < 1e-8
        assert abs(complex(*entry['doublet_transpose']['q'])-z*z) < 1e-8
    stats = validate(answer, data)
    assert len(stats['held_labels']) == 9
    assert stats['max_derivative_error'] < 1e-8
    assert stats['max_probability_error'] < 1e-8
    perm = np.arange(12)
    i,j = stats['control_labels']
    perm[i], perm[j] = j,i
    np.testing.assert_allclose(gram[perm][:,perm], gram, atol=1e-8)
    assert stats['swap_probability_change'] > .2


def test_equivariance_under_new_basis_and_relabelling(example):
    slopes, _, answer, _ = example
    rng = np.random.default_rng(845)
    basis = np.eye(24) + rng.normal(size=(24,24))*.04
    inv = np.linalg.inv(basis)
    perm = rng.permutation(12)
    seams = [(perm[i],perm[j]) for i,j in CELL_SEAMS]
    rebuilt, _ = complete(basis @ slopes[::-1] @ inv, perm[list(FACE)[::-1]], seams)
    np.testing.assert_allclose(rebuilt[perm], basis @ answer @ inv, atol=1e-8)


def test_rank_and_face_are_both_needed(example):
    slopes, _, answer, _ = example
    with pytest.raises(ValueError, match="generate twelve"):
        complete(slopes[[0,1,1]], FACE, CELL_SEAMS)
    with pytest.raises(ValueError, match="triangular face"):
        complete(slopes, (9,1,0), CELL_SEAMS)
    # The wrong third ray has the full Lie rank but fails the face test.
    with pytest.raises(ValueError, match="unequal face overlaps"):
        complete(answer[[0,1,9]], (0,1,5), CELL_SEAMS)
