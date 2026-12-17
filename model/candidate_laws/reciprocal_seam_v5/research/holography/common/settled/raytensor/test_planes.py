"""Exact rank controls and a perturbed calibration. All inputs are deterministic examples."""

import numpy as np
import pytest
from sympy import Matrix, symbols

from . import planes as p


def test_exact_kernel_and_coplanar_normals():
    a, b, c, d, e, f = symbols("a b c d e f")
    strain = Matrix([[a, b, c], [b, d, e], [c, e, f]])
    # The third normal is (1,1,0), coplanar with the first two.
    frames = [Matrix(m.tolist()) for m in p.FRAMES[:2].astype(int)]
    frames.append(Matrix([[1, 0], [-1, 0], [0, 1]]))
    readings = []
    for frame, rank in zip(frames, [3, 5, 6], strict=True):
        block = frame.T * strain * frame
        readings.extend([block[0, 0], block[1, 1], block[0, 1]])
        jac = Matrix(readings).jacobian([a, b, c, d, e, f])
        assert jac.rank() == rank
        if rank == 5:
            assert jac.nullspace() == [Matrix([0, 1, 0, 0, 0, 0])]


def test_two_plane_control_and_isotropy():
    s = np.eye(3)
    s[0, 1] = s[1, 0] = 0.3
    q = np.array(
        [
            [u @ s @ u, v @ s @ v, (u + v) @ s @ (u + v) / 2]
            for u, v in p.FRAMES.transpose(0, 2, 1)
        ]
    )
    assert np.all(q[:2] == 1) and q[2, 2] == pytest.approx(1.3)
    read = p.from_lengths(q)
    result, _, gap, res = p.recover(p.FRAMES, read)
    np.testing.assert_allclose(result, s, atol=1e-14)
    assert gap == pytest.approx(1) and res < 1e-14
    with pytest.raises(ValueError):
        p.recover(p.FRAMES[[0, 1, 1]], read)
    # An inconsistent shared tangent must leave a residual.
    read[0, 0, 0] += 0.01
    assert p.recover(p.FRAMES, read)[3] > 0.007


def test_calibration_margin():
    def rotation(a):
        x, y = np.cos(a), np.sin(a)
        return np.array([[x, -y, 0], [y, x, 0], [0, 0, 1]])

    calibrated = p.FRAMES.copy()
    calibrated[0] = rotation(0.08) @ calibrated[0]
    actual = rotation(0.01) @ calibrated
    s = np.array([[0.12, 0.05, 0.03], [0.05, 0.09, 0], [0.03, 0, -0.07]])
    data = p.restrictions(actual, s)
    data[2, 1, 1] += 0.001
    estimate, width, gap, _ = p.recover(calibrated, data, 0.001, 0.01)
    assert 0.0001 < np.linalg.norm(estimate - s) <= width < 0.012
    assert gap >= np.sqrt(1 - 4 * np.sin(0.08))
