"""Independent weighted-graph check of the sharp-position curvature identity."""

import unittest

import numpy as np
from scipy.linalg import expm


N = 5
FIBRE = 4  # two source alternatives times two reference records
LAUNCH = 2
RATES = {(0, 1): .8, (1, 2): .4, (2, 4): 1.3, (3, 4): -.7}


def block(site):
    return slice(site*FIBRE, (site+1)*FIBRE)


def hamiltonian(attached=True):
    h = np.zeros((N*FIBRE, N*FIBRE), dtype=complex)
    eye = np.eye(2)
    for j in range(N):
        on_site = np.array([[j/3, 1j-j/5], [-1j-j/5, -j/2]])
        h[block(j), block(j)] = np.kron(on_site, eye)
    for (j, k), rate in RATES.items():
        signed = np.array([[1, 1j], [1j, 1]])/np.sqrt(2)
        if (j+k) % 2:
            signed = signed @ np.diag([1, -1])
        if not attached and j == LAUNCH:
            signed = signed @ np.diag([1, .2])
        term = -rate/2*np.kron(signed, eye)
        h[block(k), block(j)] = term
        h[block(j), block(k)] = term.conj().T
    return h


def site_curvatures(h, rho):
    # d² rho/dt² = -[H,[H,rho]]. Each local reader traces its entire fibre.
    first = h @ rho - rho @ h
    second = first @ h - h @ first
    return np.array([np.trace(second[block(j), block(j)]).real for j in range(N)])


def released_density(fibre_density):
    rho = np.zeros((N*FIBRE, N*FIBRE), complex)
    rho[block(LAUNCH), block(LAUNCH)] = fibre_density
    return rho


class TestReleaseCurvature(unittest.TestCase):
    def test_arbitrary_fibre_including_entanglement_and_mixture(self):
        h = hamiltonian()
        bell = np.array([1, 0, 0, 1j])/np.sqrt(2)
        bell_density = np.outer(bell, bell.conj())
        localized = np.diag([1., 0, 0, 0])
        expected = np.array([0, .4**2/2, -(.4**2+1.3**2)/2, 0, 1.3**2/2])
        scores = np.array([7, -1, 3, 4, .5])
        for sigma in (bell_density, localized, .3*bell_density+.7*localized):
            rho = released_density(sigma)
            curvatures = site_curvatures(h, rho)
            np.testing.assert_allclose(curvatures, expected, rtol=0, atol=3e-15)
            self.assertAlmostEqual(scores @ curvatures,
                                   (.4**2*(-1-3)+1.3**2*(.5-3))/2)
            # A separate two-sided small-dwell detector check includes all
            # cubic terms of the complex preparation in the propagation.
            dt = .0002
            score = np.repeat(scores, FIBRE)
            second = -2*np.dot(score, np.diag(rho)).real
            for t in (dt, -dt):
                u = expm(-1j*t*h)
                second += np.dot(score, np.diag(u @ rho @ u.conj().T)).real
            self.assertLess(abs(second/dt**2 - scores @ expected), 1e-6)

    def test_source_selective_link_breaks_the_identity(self):
        h = hamiltonian(attached=False)
        a = site_curvatures(h, released_density(np.diag([1, 0, 0, 0])))
        b = site_curvatures(h, released_density(np.diag([0, 0, 1, 0])))
        self.assertAlmostEqual(a[4], 1.3**2/2)
        self.assertAlmostEqual(b[4], .2**2*1.3**2/2)


if __name__ == "__main__":
    unittest.main()
