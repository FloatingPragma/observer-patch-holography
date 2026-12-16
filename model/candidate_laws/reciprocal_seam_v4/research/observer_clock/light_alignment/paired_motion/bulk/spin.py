"""Apply a scalar link phase. Detect the moving charge on the opposite pitch."""

import numpy as np

from ...interchange.fork import AXES, I
from . import clock


STOP = 8
BETA = 1/256


def rows(pattern, period, axis, strength):
    """The invariant subspace constant in l,r and periodic in h."""
    h = np.arange(period)
    shifts = pattern.directions[:, 0]
    waves = np.cos(4*np.pi*(h[None, :]+shifts[:, None]/2)/period)
    phases = strength*(pattern.steps @ axis)[:, None]*waves
    links = (h[None, :]+shifts[:, None]) % period
    difference = np.eye(period)[None, :, :]-np.exp(-1j*phases[:, :, None])*np.eye(period)[links]
    g = np.sqrt(pattern.rate/2)[:, None, None]*difference
    q = np.sqrt(pattern.rate/pattern.moment)*pattern.steps.T
    moments = np.einsum("ad,dij->aij", q, g)
    return g, q, moments


def kinetic(pattern, period, axis, strength, separated=False, ports=False):
    """Full work matrix on the invariant subspace. Check against rectangular outputs."""
    g, q, d = rows(pattern, period, axis, strength)
    if ports:
        rest = g if separated else g-np.einsum("ad,aij->dij", q, d)
        record = np.kron(I, np.vstack(rest))
        if not separated:
            record = np.vstack((record, sum(np.kron(a, b) for a, b in zip(AXES, d))))
        return record.conj().T @ record
    scalar = np.einsum("d,dij->ij", np.sqrt(2*pattern.rate), g)
    matrix = np.kron(I, scalar)
    if not separated:
        for sigma, j, k in zip(AXES, (1, 2, 0), (2, 0, 1)):
            product = d[j].conj().T @ d[k]
            matrix += 1j*np.kron(sigma, product-product.conj().T)
    return matrix


def pulse(pattern, field, period, axis, beta, separated):
    # Recombination compares opposite drives with their relative minus sign.
    wave = np.exp(2j*np.pi*np.arange(period)/period)/np.sqrt(period)
    plus = np.kron(I, wave[:, None])
    minus = plus.conj()
    blocks = []
    for sign in (1, -1):
        matrix = kinetic(pattern, period, axis, sign*beta, separated)
        values, modes = np.linalg.eigh(matrix)
        if values.min() < -1e-12 or values.max() > pattern.limit+1e-12:
            raise ValueError("Work outside turn range")
        angles = clock.angle(np.clip(values, 0., pattern.limit), pattern.limit, field)
        unitary = (modes*np.exp(-1j*STOP*angles)) @ modes.conj().T
        blocks.append([plus.conj().T @ unitary @ minus, minus.conj().T @ unitary @ plus])
    return (np.asarray(blocks[0])-blocks[1])/2


def norm(matrix):
    """Acceptance from a mixed tag. One minus this value includes all refusals."""
    return float(np.vdot(matrix, matrix).real/2)


def assay(pattern, field, period=32, beta=BETA):
    if period < 8 or period % 4:
        raise ValueError("Need distinct travelling harmonics")
    k = np.array([4*np.pi/(np.sqrt(3)*period), 0., 0.])
    phase, slope = clock.mode(pattern, k, field)
    # Opposite scalar twists, with no transverse signal applied.
    eps = 2**-16
    high, low = [clock.mode(pattern, k+[s*eps, 0., 0.], field)[0] for s in (1, -1)]
    measured = (high-low)/(2*eps)
    np.testing.assert_allclose(slope, [measured, 0., 0.], rtol=2e-7, atol=1e-12)
    factor = -STOP*beta*np.exp(-1j*STOP*phase)*measured/2
    y, z = np.eye(3)[1:]
    forward, backward = pulse(pattern, field, period, y, beta, False)
    cross, reverse = pulse(pattern, field, period, z, beta, False)
    separate = pulse(pattern, field, period, y, beta, True)[0]
    a, b = reverse @ forward, backward @ cross
    errors = [np.linalg.norm(actual/factor-target, 2) for actual, target in
              zip((forward, backward, cross, reverse), (AXES[2], -AXES[2], -AXES[1], AXES[1]))]
    result = dict(period=period, velocity=float(measured), forecast=float(abs(factor)**2),
                  selected=norm(forward), separated=norm(separate),
                  max_error=float(max(errors)), opposite=norm((a-b)/2), same=norm((a+b)/2))
    return result, forward, factor
