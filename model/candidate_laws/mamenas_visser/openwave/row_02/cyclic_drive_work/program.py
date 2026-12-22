"""Meter a supplied finite work ladder in the extended cyclic optical grating."""

from functools import cache

import numpy as np

from ..cyclic_optical_recoil import scatter as optics
from ..extended_cyclic_recoil import extended

K, UNIT = extended.K, extended.UNIT
K0, TOP = 4096, 8191
TOL = 2e-8
MODES = ("bare", "echoed", "running")


@cache
def paired_levels(a, b):
    """Pair finite optical/store words without wrapping or inventing energies."""
    delta = a - b
    starts = np.arange(max(0, -delta), min(TOP, TOP - delta) + 1)
    stops = starts + delta
    if not len(starts) or not starts[0] <= K0 <= starts[-1]:
        raise ValueError("The nominated work store cannot accommodate the optical transfer")
    np.testing.assert_array_equal(a + starts, b + stops)
    assert 0 <= stops[0] <= stops[-1] <= TOP
    assert stops[0] == max(0, delta) and stops[-1] == min(TOP, TOP + delta)
    assert a + starts[-1] == b + stops[-1] <= min(a, b) + TOP
    return K0, K0 + delta


def store_block(forward, backward, a, b, levels, eta, duration, echoed):
    """Evolve an explicit work-store subspace including the unused optical words."""
    battery = tuple(sorted(set(levels)))
    dimension = 4 * len(battery)
    selected = [2 * (channel * len(battery) + battery.index(level)) + rail
                for channel, level in enumerate(levels) for rail in (0, 1)]
    loader = np.eye(dimension)[:, selected]
    np.testing.assert_array_equal(loader.T @ loader, np.eye(4))
    swap = np.kron(optics.rotation(eta, optics.X_RAIL), optics.IDENTITY)
    interaction = np.eye(dimension) + loader @ (swap - np.eye(4)) @ loader.T
    np.testing.assert_allclose(interaction.conj().T @ interaction, np.eye(dimension), atol=TOL, rtol=0)

    free = np.zeros((len(forward), dimension, dimension), dtype=complex)
    store_phases = np.empty(dimension, dtype=complex)
    for channel, (photon, material) in enumerate(((a, forward), (b, backward))):
        for index, level in enumerate(battery):
            start = 2 * (channel * len(battery) + index)
            block = slice(start, start + 2)
            free[:, block, block] = np.exp(-1j * UNIT * (photon + level)) * material
            store_phases[block] = np.exp(1j * UNIT * level)
    if echoed:
        free = np.diag(store_phases) @ free

    evolved = np.linalg.matrix_power(interaction @ free, duration) @ loader
    reduced = loader.T @ evolved
    np.testing.assert_allclose(evolved, loader @ reduced, atol=TOL, rtol=0)
    return reduced


def scatter(gap, magnitude, orientation, a, b, duration, mode, park=False, area=1.):
    """Return terminal optical/guide amplitudes and the store levels on both exits.

    Axes are marked rung, optical exit, terminal guide line, and initial
    material rail. At zero transfer the two optical labels use the same
    signed winding. The echoed store is given its own calibrated phase inverse
    between pulses. The running store evolves freely without that inverse.
    """
    if mode not in MODES or orientation not in (-1, 1) or duration <= 0:
        raise ValueError("A declared store mode, optical direction and positive exposure are required")
    if (int(a), int(b), int(magnitude)) != (a, b, magnitude) or min(a, b, magnitude) < 0:
        raise ValueError("Optical indices and the transfer magnitude must be nonnegative integers")
    a, b, magnitude = int(a), int(b), int(magnitude)
    if (magnitude == 0 and a != b) or (magnitude > 0 and a + b != K * magnitude):
        raise ValueError("The optical windings must address the declared material harmonic")
    extended.verify_folded_grating()
    forward, _, forward_basis = extended.lines_and_basis(gap, 0, park)
    backward, _, backward_basis = extended.lines_and_basis(gap, orientation * magnitude, park)
    reflected_phase = a if mode == "running" else b
    predicted, eta = optics.scatter_blocks(forward, backward, forward_basis, backward_basis,
                                           np.array([a]), np.array([reflected_phase]), duration, area)
    if mode == "bare":
        return predicted[0], eta, (K0, K0)

    levels = paired_levels(a, b)
    reduced = store_block(forward, backward, a, b, levels, eta, duration, mode == "echoed")
    incoming = reduced[..., :, :2]
    kept = forward_basis.conj().swapaxes(-1, -2) @ incoming[..., :2, :]
    kicked = backward_basis.conj().swapaxes(-1, -2) @ incoming[..., 2:, :]
    amplitude = np.stack((kept, kicked), axis=1)
    if mode == "running":
        amplitude *= np.exp(1j * K0 * UNIT * duration)
    np.testing.assert_allclose(amplitude, predicted[0], atol=TOL, rtol=0)
    return amplitude, eta, levels
