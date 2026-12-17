"""Check the seventh direction without an assumed calibration of the optical frame."""

import numpy as np
import pytest

from . import blind_bearings as m


def test_integer_ambiguity_changes_angles_without_changing_unit_tests():
    a = np.array(
        [[1, 1, 0], [1, 0, -1], [3, 2, 3], [0, 1, -1], [2, 3, 3], [1, 1, 1], [1, 0, 0]]
    )
    invisible = np.array([[-3, 3, -0.5], [3, -3, -0.5], [-0.5, -0.5, 2]])
    x = a / np.linalg.norm(a, axis=1)[:, None]
    changed = np.eye(3) + 0.1 * invisible
    assert np.linalg.eigvalsh(changed).min() > 0.3
    before = x @ x.T
    after = x @ changed @ x.T
    np.testing.assert_allclose(after.diagonal()[:6], 1, atol=1e-14)
    assert np.max(abs((after - before)[:6, :6])) > 0.1
    assert abs(after[6, 6] - 0.7) < 1e-12
    with pytest.raises(ValueError):
        m.recover(x[:6])
    assert m.det(m.products(a[:6])) == 0
    assert m.det(m.products(a[m.FIT])) != 0


def test_unrelated_probe_basis_and_reserved_line():
    rng = np.random.default_rng(8201)
    n = rng.normal(size=(8, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    other = n @ np.array([[0.2, 0.6, -0.8], [2, 1, 0.6], [1, 0.1, 1]])
    z = other @ m.recover(other[:6])
    np.testing.assert_allclose(z @ z.T, n @ n.T, atol=1e-11, rtol=0)
    with pytest.raises(ValueError):
        m.recover(np.vstack([n[:2]] * 4))
    with pytest.raises(ValueError):
        m.sorted_fronts(np.array([[0.0, 0.0], [1.0, 1.0], [0.5, 0.5]]))


def test_two_readers_and_fresh_projections():
    out = m.make()
    v = np.array(out["measured_projection_matrix"])
    # Turn the direction of inference around. Give the solver only the
    # fourth, first and second signals. Reserve all but three of the third.
    u = v[:, [3, 0, 1]]
    n = u @ m.recover(u[m.FIT])
    np.testing.assert_allclose(n @ n.T, out["angular_gram"], atol=1e-8, rtol=0)
    np.testing.assert_allclose(
        n @ np.linalg.solve(n[:3], v[:3, 2]), v[:, 2], atol=1e-10, rtol=0
    )
    assert out["new_determinant"] == 786432
    assert out["held_last_signal_error_in_its_units"] < 4e-12
    assert out["angular_gram_error"] < 4e-11
    assert out["swapped_seventh_error"] > 1.7
    assert out["synthetic_fronts"]["pairs"] == 7
    assert (
        max(x for key, x in out["synthetic_fronts"].items() if key.endswith("error"))
        < 1e-11
    )
