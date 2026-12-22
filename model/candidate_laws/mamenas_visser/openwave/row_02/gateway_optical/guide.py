"""Axial optical guide on two launch rails carrying the whole marked triplet."""

import numpy as np

from ...observer_metrology.mass import optics

MESH = optics.MESH
FREQUENCY_UNIT = optics.FREQUENCY_UNIT
IDENTITY = np.eye(2)
X_RAIL = optics.SIGMA_X
Z_RAIL = np.diag((1, -1))
RUNGS = np.array([-1, 0, 1])


def rotation(angle, axis):
    return np.cos(angle)[..., None, None] * IDENTITY - 1j * np.sin(angle)[..., None, None] * axis


def free_pair(gap, momentum, routed):
    """Use the booked rest gap with a supplied shift of the two rails."""
    momentum = np.asarray(momentum, dtype=float)
    step_angle = 2 * (momentum if routed else np.zeros_like(momentum)) / MESH
    coin = rotation(RUNGS * gap / MESH, X_RAIL)
    return coin @ rotation(step_angle[..., None], Z_RAIL) @ coin


def lines_and_basis(gap, momentum, routed):
    """Diagonalize each two-tick pair with an orthonormal basis at degeneracy."""
    pair = free_pair(gap, momentum, routed)
    adjoint = pair.conj().swapaxes(-1, -2)
    _, basis = np.linalg.eigh(0.5j * (pair - adjoint))
    eigenvalues = np.sum(basis.conj() * (pair @ basis), axis=-2)
    energies = -np.angle(eigenvalues) * MESH / 2
    order = np.argsort(energies, axis=-1, kind="stable")
    energies = np.take_along_axis(energies, order, axis=-1)
    basis = np.take_along_axis(basis, order[..., None, :], axis=-1)
    diagonalized = basis.conj().swapaxes(-1, -2) @ pair @ basis
    expected_pair = np.exp(-2j * energies / MESH)[..., None, :] * IDENTITY
    np.testing.assert_allclose(diagonalized, expected_pair, atol=2e-12, rtol=0)

    # The half trace of the two-rail pair also follows directly from Pauli axes.
    shift_cosine = np.cos(2 * np.asarray(momentum) / MESH) if routed else np.ones_like(momentum)
    half_trace = shift_cosine[..., None] * np.cos(2 * RUNGS * gap / MESH)
    expected_cosine = np.broadcast_to(half_trace[..., None], energies.shape)
    np.testing.assert_allclose(np.cos(2 * energies / MESH), expected_cosine, atol=2e-12, rtol=0)
    return pair, energies, basis


def free_lines(gap, p, routed=True):
    """Return principal energies [rung, line] and column eigenvectors [rung, rail, line]."""
    _, energies, basis = lines_and_basis(gap, p, routed)
    return energies, basis


def scattering(gap, incident, outgoing, duration, routed=True, area=1.0):
    """Keep both optical exits, terminal guide lines and incident material rails.

    The input optical arm is forward with zero incident material momentum.
    The result axes are frequency setting, rung, optical exit, terminal line,
    and incident material rail. Positive and negative incident windings set
    opposite transfer directions. Outgoing settings are winding magnitudes.
    """
    outgoing = np.atleast_1d(np.asarray(outgoing, dtype=int))
    if outgoing.ndim != 1 or np.any(outgoing < 0):
        raise ValueError("Reflected settings must be a one-dimensional list of winding magnitudes")
    blocks = duration * MESH // 2
    if blocks <= 0:
        raise ValueError("The optical exposure needs at least one two-tick block")
    eta = area * np.pi / (2 * blocks)
    momentum = np.sign(incident) * (abs(incident) + outgoing) * FREQUENCY_UNIT
    forward, _, forward_basis = lines_and_basis(gap, 0., routed)
    reflected, _, reflected_basis = lines_and_basis(gap, momentum, routed)

    free = np.zeros((len(outgoing), len(RUNGS), 4, 4), dtype=complex)
    free[..., :2, :2] = optics.optical_step(incident, 2) * forward
    free[..., 2:, 2:] = optics.optical_step(outgoing, 2)[:, None, None, None] * reflected
    pulse = np.kron(rotation(eta, optics.SIGMA_X), IDENTITY)
    exits = np.linalg.matrix_power(pulse @ free, blocks)[..., :, :2]
    forward_exits = forward_basis.conj().swapaxes(-1, -2) @ exits[..., :2, :]
    reflected_exits = reflected_basis.conj().swapaxes(-1, -2) @ exits[..., 2:, :]
    amplitude = np.stack((forward_exits, reflected_exits), axis=-3)

    # Check completeness on all superpositions of the two input rails.
    columns = amplitude.reshape(len(outgoing), len(RUNGS), 4, 2)
    gram = columns.conj().swapaxes(-1, -2) @ columns
    np.testing.assert_allclose(gram, np.broadcast_to(IDENTITY, gram.shape), atol=2e-8, rtol=0)
    return amplitude, eta
