"""Integrity controls for the spectral and source-algebra certificates."""

import numpy as np
import pytest
from scipy import sparse
import sympy as sp

from matched_einstein_limit.native_overlap_stress.commutant import kernel, matrix_units
from matched_einstein_limit.native_overlap_stress.spectral_certificate import certify


def test_dyadic_spectral_certificate_on_exact_diagonal():
    h = sparse.diags([2, 6], format="csr", dtype=np.int64)
    energy, vectors, result = certify(h, np.array([1.0, 3.0]), np.eye(2))
    np.testing.assert_array_equal(energy, [1, 3])
    np.testing.assert_array_equal(vectors, np.eye(2))
    assert result["orthogonality_F_upper"] < 1e-12
    assert result["spectral_residual_F_upper"] < 1e-12


@pytest.mark.parametrize("fault", ["energy", "vectors", "generator", "noninteger"])
def test_inconsistent_spectral_cache_is_rejected(fault):
    h = sparse.diags([2, 6], format="csr", dtype=np.int64)
    energy = np.array([1.0, 3.0])
    vectors = np.eye(2)
    if fault == "energy":
        energy[0] += 1e-5
    elif fault == "vectors":
        vectors[0, 0] += 1e-5
    elif fault == "generator":
        h[0, 0] += 1
    else:
        h = h.astype(float)
        h[0, 0] += 0.25
    with pytest.raises(AssertionError):
        certify(h, energy, vectors)


def test_two_native_coin_algebras_have_scalar_commutant():
    units = matrix_units()
    blocks = [sp.kronecker_product(m, sp.eye(2)) for m in units]
    blocks += [sp.kronecker_product(sp.eye(2), m) for m in units]
    result = kernel(blocks)
    assert result["nullspace_dimension_over_real_or_complex"] == 1


def test_removing_one_head_does_not_certify_scalar_commutant():
    blocks = [sp.kronecker_product(m, sp.eye(2)) for m in matrix_units()]
    with pytest.raises(AssertionError):
        kernel(blocks)
