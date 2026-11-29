from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser import candidate as mv
from model.candidate_laws.mamenas_visser.openwave.row_01.retained_winding import __main__ as run
from model.executable_model import carrier


def test_unital_dirichlet_identity_on_joint_complex_effect():
    rng = np.random.default_rng(1031)
    matrix = rng.normal(size=(36, 36)) + 1j*rng.normal(size=(36, 36))
    effect = matrix + matrix.conj().T
    for arm in ("registered", "first_pair_comparison_plus", "hold_first_turn"):
        ops = run.instrument(run.EDGE, arm)
        adjoint = sum(k.conj().T @ effect @ k for k in ops)
        dissipation = 2*np.trace(effect @ (effect-adjoint)).real
        commutators = sum(np.linalg.norm(effect@k - k@effect)**2 for k in ops)
        assert abs(dissipation - commutators) < 2e-10
    registered = run.instrument(run.EDGE, "registered")
    np.testing.assert_allclose(2*sum(registered[:4])-np.eye(36), run.SWAP, atol=1e-14)


@pytest.mark.parametrize("arm, expected", [("registered", 2), ("hold_first_turn", 10),
                                         ("no_commutator", 2)])
def test_dimension_directly_from_full_pair_adjoint(arm, expected):
    # Two overlapping, nonparallel seam types suffice once the graph-swap
    # proof has established equality of the local traceless coefficients.
    units = np.eye(6, dtype=complex)
    basis = [np.outer(x, x) for x in units]
    for i, j in combinations(range(6), 2):
        eij = np.outer(units[i], units[j])
        basis.extend([eij + eij.T, 1j*(eij-eij.T)])
    charges = np.stack([np.kron(a, np.eye(6)) + np.kron(np.eye(6), a) for a in basis])
    components = []
    for edge in [e for e in mv.LABELLING if e[0] == 0][:2]:
        ops = run.instrument(edge, arm)
        drift = sum(k.conj().T @ charges @ k for k in ops) - charges
        components.extend([drift.real.reshape(36, -1), drift.imag.reshape(36, -1)])
    # This route uses the full eight 36-by-36 Kraus operators, with no
    # reduction to a one-site commutant or selection of sign branches.
    values = np.linalg.svd(np.concatenate(components, axis=1), compute_uv=False)
    assert np.sum(values < 1e-8) == expected
    assert min(values[values > 1e-8]) > .01


def test_changed_comparison_preserves_geometric_covariance_and_traffic():
    x, y = mv.port_vectors()
    site_maps = carrier.automorphisms(mv.LABELLING)
    proper = 0
    for perm in site_maps:
        a = np.linalg.lstsq(x, x[list(perm)], rcond=None)[0].T
        b = np.linalg.lstsq(y, y[list(perm)], rcond=None)[0].T
        if np.linalg.det(a) < 0:
            continue
        proper += 1
        g = block_diag(a, b)
        pair = np.kron(g, g)
        edge = tuple(perm[i] for i in run.EDGE)
        for arm in ("registered", "first_pair_comparison_plus", "hold_first_turn"):
            assert np.max(abs(run.instrument(edge, arm)@pair -
                              pair@run.instrument(run.EDGE, arm))) < 2e-12
    assert proper == 60
    unlike = np.kron(np.eye(6)[3], np.eye(6)[0])
    for arm in ("registered", "first_pair_comparison_plus"):
        weights = np.linalg.norm(run.instrument(run.EDGE, arm) @ unlike, axis=1)**2
        np.testing.assert_allclose(weights, [0, .25, .25, 0, 0, .25, .25, 0], atol=1e-13)


def test_reflection_word_and_face_orientation():
    vertices, faces = run.cell_geometry()
    antipodes = [int(np.argmin(np.linalg.norm(vertices+v, axis=1))) for v in vertices]
    word = run.antipodal_word(antipodes)
    assert len(word) == 30
    assert all(tuple(sorted(e)) in mv.LABELLING for e in word)
    oriented = {tuple(face[i:]+face[:i]) for face in faces for i in range(3)}
    assert all((antipodes[a], antipodes[c], antipodes[b]) in oriented for a, b, c in faces)
