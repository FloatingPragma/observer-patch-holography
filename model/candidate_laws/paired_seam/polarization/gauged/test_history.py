"""Check both determinants against direct matrix calculations on the physical space."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ....reciprocal_seam_v6.geometry import load_sphere
from ..law import hopping
from .contact import panel, physical
from .history import histories
from .law import ANGLE, ORDER, Gauge, electric, prices


def test_projected_trace_in_every_number_sector():
    # Gauge fix the first link and the source twist to zero. The sum over
    # their copies cancels the group average, leaving 13^2 histories.
    t = panel(hopping(load_sphere(1)), [0, 16], 2)
    d = .045
    paths = list(histories(t, 8, 3, 1, d))
    assert len(paths) == ORDER**2
    for weight, path in paths:
        assert weight > 0
        assert path.attenuation <= np.exp(-2*d*8)
        assert path.phase_error < 1e-12
        np.testing.assert_allclose(path.coefficients, path.paired, atol=1e-10)
    summed = sum(w*path.coefficients for w, path in paths)
    pair = physical(t, 2, 3, 8, Gauge(kappa=0))
    for k in range(9):
        ix = np.flatnonzero(pair.number == k)
        hop = expm(-d*pair.generator[ix][:, ix].toarray())
        u = np.exp(-d*prices()[pair.fields[ix, 0]])[:, None]*hop
        np.testing.assert_allclose(summed[k], np.trace(u @ u), atol=1e-10)


def test_positive_heat_kernel_depends_on_the_price():
    np.testing.assert_allclose(np.linalg.eigvalsh(electric()), np.sort(prices()), atol=1e-12)
    assert expm(-.03*electric()).min() > 0
    centred = np.minimum(np.arange(ORDER), ORDER-np.arange(ORDER))
    assert np.fft.ifft(np.exp(-.03*centred**2/2)).real.min() < -.01


def twisted_time(theta, steps, width):
    shift = np.roll(np.eye(steps, dtype=complex), 1, axis=0)
    shift[0, -1] = -np.exp(1j*theta)
    eye = np.eye(steps)
    return (2/width)*(eye-shift) @ np.linalg.inv(eye+shift)


def determinant(blocks, masses, angles, width):
    """Two independent sides of the finite difference identity, two parity blocks."""
    n = len(angles)
    steps = len(blocks)
    size = steps*n
    twist = np.exp(1j*np.tile(angles, 2))
    deriv = np.zeros((size, size), complex)
    for i, angle in enumerate(angles):
        deriv[i::n, i::n] = twisted_time(angle, steps, width)
    kin = block_diag(*blocks)
    a = np.block([[np.zeros_like(kin), deriv-kin], [deriv+kin, np.zeros_like(kin)]])
    np.testing.assert_allclose(a+a.conj().T, 0, atol=1e-10)
    matrix = a + np.diag(np.tile(masses, 2*steps))
    eye = np.eye(2*n)
    u = eye
    factor = (2/width)**(2*size) / np.prod(1+twist)
    for t in blocks:
        b = np.block([[t, np.diag(masses)], [np.diag(masses), -t]])
        plus = eye + (width/2)*b
        factor *= np.linalg.det(plus)
        u = np.linalg.solve(plus, eye-(width/2)*b) @ u
    ref = factor*np.linalg.det(eye+twist[:, None]*u)
    np.testing.assert_allclose(np.linalg.det(matrix), ref, rtol=2e-10)
    return matrix


@pytest.mark.parametrize("steps", [2, 4, 8])
def test_sign_comparison_and_minimum_derivative(steps):
    width = .08
    angles = ANGLE*np.array([3, -6])
    t = panel(hopping(load_sphere(1)), [0, 16], 1)
    phases = np.exp(1j*ANGLE*3*np.arange(steps)**2)
    blocks = [t*np.array([[1, z.conjugate()], [z, 1]]) for z in phases]
    for masses in ([4, 8], [2, 2], [0, 3]):
        mat = determinant(blocks, masses, angles, width)
        value = np.linalg.det(mat)
        for signs in product([-1, 1], repeat=2):
            signed = determinant(blocks, np.multiply(masses, signs), angles, width)
            assert abs(np.linalg.det(signed)) <= (1+1e-10)*value.real
        mu = masses[0]
        if mu:
            inverse = np.linalg.inv(mat)
            derivative = np.sum(inverse.diagonal()[::2]).real
            freq = np.linalg.eigvalsh(-1j*twisted_time(angles[0], steps, width))
            floor = 2*np.sum(mu / (freq**2 + mu**2 + (t@t)[0, 0].real))
            assert derivative >= floor - 1e-10
