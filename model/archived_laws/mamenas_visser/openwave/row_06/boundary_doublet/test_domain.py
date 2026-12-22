import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_06.boundary_doublet.measure import (
    exact_witness,
    physical_domain,
    spin_two,
)


def test_angular_projector_agrees_with_three_axis_casimir():
    from model.candidate_laws.mamenas_visser import candidate as law

    sums = [
        1j * (np.kron(law.hat(a), np.eye(3)) + np.kron(np.eye(3), law.hat(a)))
        for a in np.eye(3)
    ]
    casimir = sum(h @ h for h in sums)
    expected = casimir @ (casimir - 2 * np.eye(9)) / 24
    actual = spin_two(np.eye(9).reshape(3, 3, 9), 0).reshape(9, 9)
    np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1e-12)
    assert np.linalg.matrix_rank(actual) == 5


def test_witness_excludes_each_pure_or_mixed_boundary_preparation():
    basis, grams, _ = physical_domain()
    _, w = exact_witness(basis)
    assert grams == [21, 20, 20, 20]
    np.testing.assert_allclose(w, [5 / 21, 1 / 6, 1 / 6, 1 / 6], rtol=0.0, atol=1e-12)
