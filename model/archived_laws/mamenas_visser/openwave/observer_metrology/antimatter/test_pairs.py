import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_09.__main__ import frame
from .__main__ import EDGE, conjugation_audit, local_bases, pair_records, retained_pair


def test_reduced_pair_matches_full_six_level_native_service():
    for b in (0, 1):
        modes = np.pad(frame(EDGE, b), ((3*b, 3*(1-b)), (0, 0)))
        v = np.kron(modes[:, 2], modes[:, 0])
        rho = np.outer(v, v.conj())
        for edge in (EDGE, EDGE[::-1]):
            rho = (rho + law.channel(law.pair_kraus(law.seam_kraus(edge, 2**0.5)), rho)) / 2
        meter = np.kron(modes, modes)
        p = np.diag(meter.conj().T @ rho @ meter).real.reshape(3, 3)
        np.testing.assert_allclose(p, pair_records(b, True)[2][:3, :3], atol=1e-14)


def test_host_return_and_zero_mean_are_insufficient_for_annihilation():
    p = pair_records(0, True)[128]
    assert p[1, 1] > 0.05
    assert abs((p * (np.arange(4)[:, None] == 3)).sum()) < 1e-14
    assert np.max(abs(p[:3, :3].sum(0) - p[:3, :3].sum(1)[::-1])) < 1e-13
    control = pair_records(0, True, dephase=True)[128]
    assert np.max(abs(control - p)) > 0.01


def test_conjugation_and_sector_mutation_sensitivity():
    assert conjugation_audit()["oriented_contrast_settings"] == 180
    # A complex phase and a sector swap are admissible detector-integrity mutations.
    k = np.diag([1, 1j, 1, 1, 1, 1])
    v = np.ones(6) / np.sqrt(6)
    rho = np.outer(v, v)
    assert np.max(abs(k @ rho @ k.conj().T - (k @ rho @ k.conj().T).conj())) > 0.1
    swap = np.eye(6)[[3, 1, 2, 0, 4, 5]]
    assert np.max(abs(law.SECTORS[0] @ swap @ law.SECTORS[1])) == 1


def test_singlet_witness_operator_independently_of_source():
    effect = np.zeros((9, 9), complex)
    for basis in local_bases():
        np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=2e-15)
        for column in basis.T:
            v = np.kron(column, column.conj())
            effect += np.outer(v, v.conj())
    phi = np.eye(3).ravel()/np.sqrt(3)
    np.testing.assert_allclose(effect, np.eye(9)+3*np.outer(phi, phi), atol=2e-15)


def test_retained_outputs_against_full_six_level_sign_instrument():
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    for b in (0, 1):
        modes = np.pad(frame(EDGE, b), ((3*b, 3*(1-b)), (0, 0)))
        v = np.kron(modes[:, 2], modes[:, 0])
        pick = [6*i+j for i in range(3*b, 3*b+3) for j in range(3*b, 3*b+3)]
        for sign, rho in zip((1, -1), retained_pair(b), strict=True):
            out = (v+sign*swap@v)/2
            density = law.channel(law.pair_kraus(law.seam_kraus(EDGE, 0.0 if sign==1 else 2**0.5)),
                                  np.outer(out, out.conj()))
            np.testing.assert_allclose(rho, density[np.ix_(pick, pick)], atol=2e-15)
        # A common real rotation leaves the spin-zero vector invariant.
        u = law.seam_kraus(EDGE, 2**0.5)[b][3*b:3*b+3, 3*b:3*b+3]
        phi = np.eye(3).ravel()/np.sqrt(3)
        np.testing.assert_allclose(np.kron(u, u) @ phi, phi, atol=2e-15)
        for rho in retained_pair(b, erase=True):
            np.testing.assert_allclose(rho, np.eye(9)/18, atol=2e-15)
            assert abs(np.vdot(phi, rho @ phi)/np.trace(rho) - 1/9) < 1e-15
