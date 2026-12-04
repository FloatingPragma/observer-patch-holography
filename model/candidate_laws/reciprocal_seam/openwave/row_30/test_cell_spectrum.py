"""Check the passive port spectrum without eliminating a mouth or an interior coordinate."""

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_30 import cell_spectrum as study


def full_symbol(phases):
    board = study.port_board()
    # Write twice the one-stock energy directly, one physical bond at a time.
    h = sp.zeros(24)
    for cell in (0, 12):
        for a, b in board.internal_edges:
            i, j = cell+a, cell+b
            h[i, i] += 17
            h[j, j] += 17
            h[i, j] -= 1
            h[j, i] -= 1
    for i, phase in zip([0, 2, 8], phases, strict=True):
        h[i, i] += 17
        h[i+12, i+12] += 17
        h[i, i+12] -= phase
        h[i+12, i] -= sp.conjugate(phase)
    return h


def test_full_24_port_characteristic_including_singular_energies():
    p, q, flat = study.polynomials()
    for phases in ((1, 1, 1), (1, -1, 1), (1, 1, sp.I)):
        # Shift the physical spectrum before extracting polynomial coefficients.
        direct = (full_symbol(phases) - 85*sp.eye(24)).charpoly().all_coeffs()
        rho_squared = abs(sum(phases))**2
        assert direct == (flat * (p**2 - rho_squared*q**2)).all_coeffs()


def test_two_translations_give_the_exact_rank_two_determinant():
    # Treat a phase and its inverse as Laurent variables. This checks every phase pair.
    z, w, a, b = sp.symbols("z w a b", nonzero=True)
    phases = sp.diag(1, z, w)
    exchange = sp.zeros(3).row_join(phases).col_join(phases.inv().row_join(sp.zeros(3)))
    lift = sp.diag(sp.ones(3, 1), sp.ones(3, 1))
    assert exchange**2 == sp.eye(6)
    pair = a*sp.eye(6) - exchange
    d = a*a-1
    assert pair.det(method="domain-ge").expand() == (d**3).expand()
    assert pair*(a*sp.eye(6)+exchange) == d*sp.eye(6)
    reduced = d*sp.eye(2) + b*lift.T*(a*sp.eye(6)+exchange)*lift
    rho2 = (1+z+w)*(1+1/z+1/w)
    assert sp.cancel(reduced.det() - ((d+3*a*b)**2 - b*b*rho2)) == 0


def test_predicted_branches_against_independent_complex_held_phase_matrix():
    p, q, flat = study.polynomials()
    phases = np.exp(1j*np.array([0., 0.914, -1.802]))
    actual = np.linalg.eigvalsh(np.asarray(full_symbol(phases), dtype=complex))
    # Use exact isolating intervals for the flat polynomial, including multiplicity.
    stationary = [float((lo + hi)/2) for (lo, hi), m in flat.intervals(eps=sp.Rational(1, 10**12)) for _ in range(m)]
    moving = []
    for sign in (-1, 1):
        coeff = np.polyadd(p.all_coeffs(), np.asarray(q.all_coeffs()) * (sign * abs(sum(phases))))
        moving.extend(np.roots(np.asarray(coeff, dtype=float)))
    np.testing.assert_allclose(actual, 85 + np.sort(np.array([*stationary, *moving])), rtol=0, atol=1e-8)
    assert matches(study.OUT, study.report())


def test_real_space_untwisted_arrays_contain_both_valleys_only_at_allowed_periods():
    # Assemble the two finite arrays from actual bonds without inserting Bloch phases.
    # Each allowed valley contributes two lines at each of the seven energies.
    p, _, _ = study.polynomials()
    valley_energies = [(85 + float((lo+hi)/2))/2
                       for (lo, hi), _ in p.intervals(eps=sp.Rational(1, 10**12))]
    internal = study.port_board().internal_edges
    for period, multiplicity in ((3, 4), (4, 0)):
        sites = np.arange(24*period**2).reshape(period, period, 2, 12)
        bonds = []
        for m in range(period):
            for n in range(period):
                for cell in sites[m, n]:
                    bonds.extend((cell[i], cell[j]) for i, j in internal)
                for mouth, dm, dn in ((0, 0, 0), (2, -1, 0), (8, 0, -1)):
                    neighbour = sites[(m+dm) % period, (n+dn) % period, 1, mouth]
                    bonds.append((sites[m, n, 0, mouth], neighbour))
        left, right = np.array(bonds).T
        degrees = np.bincount(np.concatenate((left, right)), minlength=sites.size)
        hamiltonian = np.diag(8.5*degrees)
        hamiltonian[left, right] = hamiltonian[right, left] = -.5
        levels = np.linalg.eigvalsh(hamiltonian)
        for energy in valley_energies:
            assert np.count_nonzero(abs(levels-energy) < 1e-8) == multiplicity
