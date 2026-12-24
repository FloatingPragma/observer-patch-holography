"""Check the determinant constraint and the common-direction tail bound."""

import numpy as np
import pytest

from . import symmetry


def test_reciprocal_mixing():
    rng = np.random.default_rng(108)
    root = rng.normal(size=(4, 4))
    cov = root@root.T+np.eye(4)
    rotations = np.array([[0., 1.], [-1., 0.]])
    for sign in (-1, 1):
        p = np.array([[1., 2.], [0., sign]])
        q = np.array([[2., -1.], [3., 1.]])
        a = rng.normal(size=(8, 2, 2))
        a[0] = np.eye(2)
        clean = p@(a+a.transpose(0, 2, 1))@q
        direction = np.linalg.inv(p.T)@rotations@np.linalg.inv(q.T)
        normalized = direction.ravel()
        normalized /= np.sqrt(normalized@cov@normalized)
        check = symmetry.test_pair(clean, cov)
        assert check['sign'] == sign
        assert check['score'] < 1.e-10
        noise = rng.normal(size=(8, 4))@np.linalg.cholesky(cov).T
        check = symmetry.test_pair(20*clean+noise.reshape(clean.shape), cov)
        assert check['sign'] == sign
        assert check['score'] <= np.linalg.norm(noise@normalized)**2+1.e-9
        # A true symmetric calibration cannot acquire the other orientation
        # without an error at least as large as the distance to singularity.
        flipped = clean.copy()
        flipped[0, 0] *= -1
        check = symmetry.test_pair(flipped, cov)
        error = (flipped[0]-clean[0]).ravel()
        assert check['sign'] != sign
        assert check['error'] <= error@np.linalg.solve(cov, error)


def test_wrong_orientation_at_rank_three():
    # I, diag(1,-1), J span a hyperplane. Its only normal, the symmetric
    # exchange matrix, has determinant -1. The first determinant is positive.
    r = np.zeros((8, 2, 2))
    r[:3] = 12*np.array([np.eye(2), np.diag([1, -1]), [[0, 1], [-1, 0]]])
    assert np.linalg.matrix_rank(r.reshape(8, 4)) == 3
    for table in (r, r[:, :, ::-1]):
        result = symmetry.test_pair(table, np.eye(4))
        assert result['error'] == pytest.approx(144.)
        assert result['multiplier'] == 144
        assert result['score'] == pytest.approx(144.)
    r[0] = 0.
    assert symmetry.test_pair(r, np.eye(4))['sign_tail'] == 1.
    assert symmetry.test_pair(r, np.zeros((4, 4))) == {'status':'unresolved'}
    assert symmetry.test_pair(None, None) == {'status':'unresolved'}
