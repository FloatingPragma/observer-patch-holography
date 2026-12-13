"""Cross the integer bound with independent propagations and spectral quadrature."""

from fractions import Fraction
from math import sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import weak_unwatched as u

r = u.r


def test_integer_enclosure():
    result = u.certificate()
    assert Fraction(result["amplitude_lower"]) > Fraction(1, 10**10)
    p = np.array(u.angular_packet(), float)
    b = np.array(u.blank(), float)
    _, packet, blank, _ = r.states()
    np.testing.assert_allclose(p/np.linalg.norm(p), packet, atol=1e-10, rtol=0)
    np.testing.assert_allclose(b/np.linalg.norm(b), blank, atol=1e-12, rtol=0)


def test_second_order_from_independent_local_records():
    v, a = r.calibration()
    k = r.c.chamber()[0]/2
    # Reconstruct the instantaneous coefficient independently by summing
    # adjacent pairs of L and D positions, with both assignments.
    _, column, blank, _ = r.states()
    adj = r.c.angular.w.ob.marker.geometry()[0]
    addr = r.inv.WORDS[:, 3:]
    select = adj[addr[:, 0], addr[:, 1]]*(addr == r.hop.A).any(axis=1)
    slope = (np.repeat(blank, 72) @ (select*column))/4
    assert abs(slope+a @ (k @ v)) < 1e-12
    assert .00708 < slope**2 < .00709
    assert abs(a @ v) < 1e-15
    # Integrate the ordered pair of openings with Gauss-Legendre instead
    # of a Taylor series. Retain the imaginary part and its sign.
    nodes, weights = np.polynomial.legendre.leggauss(28)
    times = (1+nodes)/2
    f = np.array([a @ expm_multiply((-1j*t)*k, v) for t in times])
    second = weights @ ((1-times)*np.exp(1j*sum(r.prices())*times)*f**2)/12
    values, norm = u.moments(u.angular_packet(), u.blank())
    real, imag = map(float, u.integral(values, norm))
    assert abs(complex(real, imag)-second) < 3e-10
    assert abs(second) > .000067


def test_aperture_cannot_receive_an_arbitrary_qubit_in_the_charged_output():
    # The two local dihedral stabilizers act separately, including at the
    # lower price. Check the intertwiner dimension on the actual columns.
    c, inv = u.c, u.inv
    for port in (r.hop.A, r.hop.B):
        # The two binary lifts induce the same slot permutation. Reflections
        # of the unmarked graph instead use the antipode times a proper turn.
        adj = c.angular.w.ob.marker.geometry()[0]
        opposite = c.angular.w.ob.chamber()[2]
        perms = [p for rot in c.angular.actions()[0] for p in (rot, opposite[rot])
                 if p[port] == port]
        assert len(set(map(tuple, perms))) == len(perms) == 10
        assert all(np.array_equal(adj, adj[p][:, p]) for p in perms)
        blank, packet = r.hop.blank(), inv.next_line()
        big = np.repeat(blank, 72, axis=0)/sqrt(72)
        equations = []
        for p in perms:
            op = inv.move(p)
            a, b = big.T @ (op @ big), packet.T @ (op @ packet)
            np.testing.assert_allclose(op @ big, big @ a, atol=1e-12, rtol=0)
            np.testing.assert_allclose(op @ packet, packet @ b, atol=1e-12, rtol=0)
            equations.append(np.kron(a, np.eye(4))-np.kron(np.eye(3), b.T))
        s = np.linalg.svd(np.vstack(equations), compute_uv=False)
        assert s[-1] < 1e-11 and s[-2] > 1
