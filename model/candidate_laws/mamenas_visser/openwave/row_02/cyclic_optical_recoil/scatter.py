"""A commensurate optical grating on the measured native cyclic period."""

from functools import cache
from math import pi

import numpy as np

from ..gateway_cyclic_clock import measure as cyclic
from ..gateway_optical.guide import IDENTITY, X_RAIL, Z_RAIL, rotation

K = 1024
N = cyclic.N
PERIOD_BOOKINGS = 2 * N
UNIT = 2 * pi / (N * K)
RUNGS = cyclic.RUNGS
TOL = cyclic.TOL


def folded_grating(winding):
    """Average the photon phase over the folds at each of the five cyclic sites."""
    sites = np.arange(N)[None, :] + N * np.arange(K)[:, None]
    return np.exp(1j * UNIT * winding * sites).mean(axis=0)


@cache
def verify_folded_grating():
    """Check common spatial phase, off-grid cancellation and cyclic aliasing."""
    positions = np.arange(N)
    for m in (-3, -2, -1, 1, 2, 3):
        expected = np.exp(2j * pi * m * positions / N)
        np.testing.assert_allclose(folded_grating(K * m), expected, atol=TOL, rtol=0)
        for offset in (-1, 1):
            np.testing.assert_allclose(folded_grating(K * m + offset), 0., atol=TOL, rtol=0)
    np.testing.assert_allclose(folded_grating(3 * K), folded_grating(-2 * K), atol=TOL, rtol=0)


@cache
def logical_block(gap, m, park=False):
    """Return the measured cyclic period on each rung at signed winding m."""
    q = 2 * pi * m / N
    coin = rotation(RUNGS * gap / 2, X_RAIL)
    shift = rotation(0. if park else q, Z_RAIL)
    pair = coin @ shift @ coin

    # Evolve both incident rails through the full five-cell native countershift.
    # In particular, the receiver's Fourier direction is fixed by that code.
    fourier = np.exp(1j * q * np.arange(N)) / np.sqrt(N)
    input_rails = np.broadcast_to(IDENTITY[:, None, None, :] * fourier[None, None, :, None],
                                  (2, len(RUNGS), N, 2))
    direct = cyclic.period(input_rails, gap, park)
    predicted = np.einsum("roi,j->irjo", pair, fourier)
    np.testing.assert_allclose(direct, predicted, atol=TOL, rtol=0)
    return pair


@cache
def lines_and_basis(gap, m, park=False):
    """Return the cyclic period, signed principal phases and column eigenvectors."""
    pair = logical_block(gap, m, park)
    adjoint = pair.conj().swapaxes(-1, -2)
    _, basis = np.linalg.eigh(.5j * (pair - adjoint))
    values = np.sum(basis.conj() * (pair @ basis), axis=-2)
    lines = -np.angle(values)
    order = np.argsort(lines, axis=-1, kind="stable")
    lines = np.take_along_axis(lines, order, axis=-1)
    basis = np.take_along_axis(basis, order[:, None, :], axis=-1)
    np.testing.assert_allclose(basis.conj().swapaxes(-1, -2) @ pair @ basis,
                               np.exp(-1j * lines)[:, None, :] * IDENTITY, atol=TOL, rtol=0)
    half_trace = np.cos(gap * RUNGS) * (1. if park else np.cos(2*pi*m/N))
    np.testing.assert_allclose(np.cos(lines), np.broadcast_to(half_trace[:, None], lines.shape),
                               atol=TOL, rtol=0)
    return pair, lines, basis


def free_lines(gap, m, park=False):
    """Return increasing signed phases per period and their column eigenvectors."""
    _, lines, basis = lines_and_basis(gap, m, park)
    return lines, basis


def scatter(gap, magnitude, orientation, incident_windings, duration, park=False, area=1.0):
    """Resolve every optical exit and guide line for both raw input rails.

    The incident and reflected absolute windings sum to K*magnitude. Their
    signs are orientation and its opposite. The material starts at m=0 and
    its reflected sector has m=orientation*magnitude. The output axes are
    optical setting, rung, optical exit, terminal line, and initial rail.
    """
    if orientation not in (-1, 1) or magnitude <= 0:
        raise ValueError("An incident direction and a positive winding transfer are required")
    if duration <= 0:
        raise ValueError("Scattering requires at least one full cyclic period")
    incident = np.atleast_1d(np.asarray(incident_windings, dtype=int))
    reflected = K * magnitude - incident
    if incident.ndim != 1 or np.any(incident <= 0) or np.any(reflected < 0):
        raise ValueError("Incident windings must be in the range from one to K times the transfer")

    verify_folded_grating()
    forward, _, forward_basis = lines_and_basis(gap, 0, park)
    backward, _, backward_basis = lines_and_basis(gap, orientation * magnitude, park)
    return scatter_blocks(forward, backward, forward_basis, backward_basis,
                          incident, reflected, duration, area)


def scatter_blocks(forward, backward, forward_basis, backward_basis, incident, reflected, duration, area):
    """Couple a pair of full-period blocks to the same two optical modes."""
    free = np.zeros((len(incident), len(RUNGS), 4, 4), dtype=complex)
    free[..., :2, :2] = np.exp(-1j * UNIT * incident)[:, None, None, None] * forward
    free[..., 2:, 2:] = np.exp(-1j * UNIT * reflected)[:, None, None, None] * backward
    eta = area * pi / (2 * duration)
    pulse = np.kron(rotation(eta, X_RAIL), IDENTITY)
    exits = np.linalg.matrix_power(pulse @ free, duration)[..., :, :2]
    forward_exits = forward_basis.conj().swapaxes(-1, -2) @ exits[..., :2, :]
    reflected_exits = backward_basis.conj().swapaxes(-1, -2) @ exits[..., 2:, :]
    amplitudes = np.stack((forward_exits, reflected_exits), axis=-3)

    columns = amplitudes.reshape(len(incident), len(RUNGS), 4, 2)
    gram = columns.conj().swapaxes(-1, -2) @ columns
    np.testing.assert_allclose(gram, np.broadcast_to(IDENTITY, gram.shape), atol=2e-8, rtol=0)
    return amplitudes, eta
