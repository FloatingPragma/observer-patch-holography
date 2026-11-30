"""An independently booked twenty-port countershift on the shared optical rods."""

from functools import cache
from itertools import pairwise
from math import pi

import numpy as np

from ..cyclic_optical_recoil import scatter as coarse
from ..gateway_cyclic_clock import measure as cyclic
from ..gateway_dual_return import measure as returned

N = 10
K, UNIT = coarse.K, coarse.UNIT
PERIOD_BOOKINGS = 4 * N
IDENTITY, X_RAIL, Z_RAIL = coarse.IDENTITY, coarse.X_RAIL, coarse.Z_RAIL
RUNGS, TOL = cyclic.RUNGS, cyclic.TOL
MATCHINGS = (
    tuple((2*j, 2*j + 1) for j in range(N)),
    tuple((2*j + 1, (2*j + 2) % (2*N)) for j in range(N)),
)


def verify_contacts(route_row, clear, other):
    """Check both joint filter dispositions on every actual local or gateway seam."""
    path = route_row["cycle"]
    links = route_row["links"]
    assert len(path) == len(links) == 2 * N
    assert [link["ports"] for link in links] == [list(pair) for pair in pairwise((*path, path[0]))]
    u, v = np.r_[clear, np.zeros(3)], np.r_[other, np.zeros(3)]
    np.testing.assert_allclose(np.array((u, v)) @ np.array((u, v)).conj().T,
                               IDENTITY, atol=TOL, rtol=0)
    for start, finish in ((u, v), (v, u)):
        basis = [np.outer(start, finish)]
        for marked in np.eye(6)[3:]:
            basis.extend((np.outer(marked, finish), np.outer(start, marked)))
        left, right = cyclic.membership(finish), cyclic.membership(start)
        for link in links:
            edge = tuple(link["labels"])
            for sign, parity in (("+", 1), ("-", -1)):
                turn = cyclic.optical.continuation.full_turn(edge, sign)
                reference = np.zeros((6, 6))
                reference[:3, :3], reference[3:, 3:] = returned.calibrated_turns(edge, sign)
                for wave in basis:
                    stepped = turn @ ((wave + parity * wave.T) / 2) @ turn.T
                    corrected = reference.T @ stepped @ reference
                    moved = left @ corrected @ right.T
                    np.testing.assert_allclose(moved, parity * wave.T / 2, atol=TOL, rtol=0)
                    np.testing.assert_allclose(corrected - moved, wave / 2, atol=TOL, rtol=0)


def half_shift(wave, park=False):
    """Move a ten-cell two-rail field by one physical cell in each direction."""
    if wave.shape[-2:] != (N, 2):
        raise ValueError("The extended shift needs ten pairs of rails")
    ports = wave.copy().reshape(*wave.shape[:-2], 2 * N)
    for layer in (MATCHINGS[0], MATCHINGS[0] if park else MATCHINGS[1]):
        for left, right in layer:
            ports[..., [left, right]] = ports[..., [right, left]]
    return ports.reshape(wave.shape)


def native_half(wave, gap, park):
    prepared = cyclic.coin(wave, gap / 2)
    return cyclic.coin(half_shift(prepared, park), gap / 2)


def aperture(q):
    phase = np.exp(1j * q * np.arange(N)) / np.sqrt(N)
    waves = np.broadcast_to(IDENTITY[:, None, None, :] * phase[None, None, :, None],
                            (2, len(RUNGS), N, 2))
    return phase, waves


@cache
def half_block(gap, m, park=False):
    """Verify the half-period matrix on both rails against the full native field."""
    q = 2*pi*m/N
    coin = coarse.rotation(RUNGS * gap / 4, X_RAIL)
    shift = coarse.rotation(0. if park else q, Z_RAIL)
    pair = coin @ shift @ coin
    phase, waves = aperture(q)
    np.testing.assert_allclose(native_half(waves, gap, park), np.einsum("roi,j->irjo", pair, phase),
                               atol=TOL, rtol=0)
    return pair


@cache
def lines_and_basis(gap, m, park=False):
    """Return the common-period matrix, signed phases and column eigenvectors."""
    half = half_block(gap, m, park)
    pair = half @ half
    q = 2*pi*m/N
    phase, waves = aperture(q)
    native = native_half(native_half(waves, gap, park), gap, park)
    np.testing.assert_allclose(native, np.einsum("roi,j->irjo", pair, phase), atol=TOL, rtol=0)
    _, basis = np.linalg.eigh(.5j * (pair - pair.conj().swapaxes(-1, -2)))
    lines = -np.angle(np.sum(basis.conj() * (pair @ basis), axis=-2))
    order = np.argsort(lines, axis=-1, kind="stable")
    lines = np.take_along_axis(lines, order, axis=-1)
    basis = np.take_along_axis(basis, order[:, None, :], axis=-1)
    np.testing.assert_allclose(basis.conj().swapaxes(-1, -2) @ pair @ basis,
                               np.exp(-1j * lines)[:, None, :] * IDENTITY, atol=TOL, rtol=0)
    half_trace = np.cos(RUNGS * gap / 2) * (1. if park else np.cos(q))
    trace = np.broadcast_to((2 * half_trace**2 - 1)[:, None], lines.shape)
    np.testing.assert_allclose(np.cos(lines), trace, atol=TOL, rtol=0)
    return pair, lines, basis


def free_lines(gap, m, park=False):
    """Return increasing signed phases and their column eigenvectors."""
    _, lines, basis = lines_and_basis(gap, m, park)
    return lines, basis


def folded_grating(winding):
    """Average the folded optical phase at each half-rod position."""
    positions = (np.arange(N)[None, :] + N * np.arange(K)[:, None]) / 2
    return np.exp(1j * UNIT * winding * positions).mean(axis=0)


@cache
def verify_folded_grating():
    positions = np.arange(N)
    for m in (-3, -2, -1, 1, 2, 3):
        np.testing.assert_allclose(folded_grating(K * m), np.exp(2j*pi*m*positions/N),
                                   atol=TOL, rtol=0)
        for offset in (-1, 1):
            np.testing.assert_allclose(folded_grating(K * m + offset), 0., atol=TOL, rtol=0)
    overlap = np.vdot(folded_grating(3*K), folded_grating(-2*K)) / N
    np.testing.assert_allclose(overlap, 0., atol=TOL, rtol=0)


def scatter(gap, magnitude, orientation, incident, duration, park=False, area=1.):
    """Couple photon exits to the independent native cycle at the common period."""
    if orientation not in (-1, 1) or magnitude <= 0 or duration <= 0:
        raise ValueError("An incident direction, positive transfer and full exposure are required")
    incident = np.atleast_1d(np.asarray(incident, dtype=int))
    reflected = K * magnitude - incident
    if incident.ndim != 1 or np.any(incident <= 0) or np.any(reflected < 0):
        raise ValueError("Incident windings must be in the range from one to K times the transfer")
    verify_folded_grating()
    forward, _, forward_basis = lines_and_basis(gap, 0, park)
    backward, _, backward_basis = lines_and_basis(gap, orientation * magnitude, park)
    return coarse.scatter_blocks(forward, backward, forward_basis, backward_basis,
                                 incident, reflected, duration, area)
