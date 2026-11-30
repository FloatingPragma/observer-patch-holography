"""Resolve each native matching in its own staggered aperture."""

from functools import cache
from math import pi

import numpy as np

from ..cyclic_optical_recoil import scatter as coarse
from ..gateway_cyclic_clock import measure as cyclic

N, K, UNIT = coarse.N, coarse.K, coarse.UNIT
PERIOD_BOOKINGS = coarse.PERIOD_BOOKINGS
folded_grating = coarse.folded_grating
IDENTITY, X_RAIL, Z_RAIL = coarse.IDENTITY, coarse.X_RAIL, coarse.Z_RAIL
RUNGS, TOL = cyclic.RUNGS, cyclic.TOL
ORIGINAL = np.arange(2 * N).reshape(N, 2)
STAGGERED = np.column_stack((ORIGINAL[:, 1], np.roll(ORIGINAL[:, 0], -1)))
APERTURES = (ORIGINAL, STAGGERED, ORIGINAL)
MATCHINGS = cyclic.layers(False)


def half_shift(wave, stage, park=False):
    """Apply matching 0 or 1 and read the rails in the next aperture."""
    if stage == "first":
        stage = 0
    elif stage == "second":
        stage = 1
    if stage not in (0, 1) or wave.shape[-2:] != (N, 2):
        raise ValueError("A half step needs matching 0 or 1 and five pairs of rails")
    if park:
        return wave
    ports = np.empty((*wave.shape[:-2], 2 * N), dtype=wave.dtype)
    ports[..., APERTURES[stage]] = wave
    for left, right in MATCHINGS[stage]:
        ports[..., [left, right]] = ports[..., [right, left]]
    return ports[..., APERTURES[stage + 1]]


def native_half(wave, gap, stage, park):
    """Apply an independently set quarter coin on either side of a native match."""
    prepared = cyclic.coin(wave, gap / 2)
    return cyclic.coin(half_shift(prepared, stage, park), gap / 2)


def wave_at(q, offset):
    phase = np.exp(1j * q * (np.arange(N) + offset)) / np.sqrt(N)
    wave = np.broadcast_to(IDENTITY[:, None, None, :] * phase[None, None, :, None],
                           (2, len(RUNGS), N, 2))
    return phase, wave


@cache
def half_block(gap, m, park=False):
    """Return the same half-period block in the two compatible Fourier frames."""
    q = 2 * pi * m / N
    coin = coarse.rotation(RUNGS * gap / 4, X_RAIL)
    shift = coarse.rotation(0. if park else q / 2, Z_RAIL)
    pair = coin @ shift @ coin
    offsets = (0., 0., 0.) if park else (0., .5, 0.)
    for stage in (0, 1):
        _, wave = wave_at(q, offsets[stage])
        next_phase, _ = wave_at(q, offsets[stage + 1])
        direct = native_half(wave, gap, stage, park)
        predicted = np.einsum("roi,j->irjo", pair, next_phase)
        np.testing.assert_allclose(direct, predicted, atol=TOL, rtol=0)
    return pair


@cache
def logical_block(gap, m, park=False):
    """Return the full period at the original aperture and check both matchings."""
    half = half_block(gap, m, park)
    pair = half @ half
    phase, wave = wave_at(2 * pi * m / N, 0.)
    actual = native_half(native_half(wave, gap, 0, park), gap, 1, park)
    np.testing.assert_allclose(actual, np.einsum("roi,j->irjo", pair, phase), atol=TOL, rtol=0)
    return pair


@cache
def lines_and_basis(gap, m, park=False):
    """Return the full period, its increasing signed phases, and column eigenvectors."""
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
    half_trace = np.cos(gap * RUNGS / 2) * (1. if park else np.cos(pi*m/N))
    full_trace = np.broadcast_to((2 * half_trace**2 - 1)[:, None], lines.shape)
    np.testing.assert_allclose(np.cos(lines), full_trace, atol=TOL, rtol=0)
    return pair, lines, basis


def free_lines(gap, m, park=False):
    """Return only the increasing signed phases and their column eigenvectors."""
    _, lines, basis = lines_and_basis(gap, m, park)
    return lines, basis


def scatter(gap, magnitude, orientation, incident, duration, park=False, area=1.):
    """Apply the common optical grating at the restored full-period aperture."""
    if orientation not in (-1, 1) or magnitude <= 0 or duration <= 0:
        raise ValueError("An incident direction, positive transfer and full exposure are required")
    incident = np.atleast_1d(np.asarray(incident, dtype=int))
    reflected = K * magnitude - incident
    if incident.ndim != 1 or np.any(incident <= 0) or np.any(reflected < 0):
        raise ValueError("Incident windings must be in the range from one to K times the transfer")
    coarse.verify_folded_grating()
    forward, _, forward_basis = lines_and_basis(gap, 0, park)
    backward, _, backward_basis = lines_and_basis(gap, orientation * magnitude, park)
    return coarse.scatter_blocks(forward, backward, forward_basis, backward_basis,
                                 incident, reflected, duration, area)
