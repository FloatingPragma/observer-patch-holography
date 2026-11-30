"""A relative-position momentum brake with an independent cold receiver."""

from functools import cache

import numpy as np

from ..cyclic_drive_work import program as work_store
from ..cyclic_optical_recoil import scatter as optics
from ..extended_cyclic_recoil import extended

N, UNIT = extended.N, extended.UNIT
MOMENTA = (0, -1, 1, -2, 2)
MODES = ("bare", "refocused", "running", "idle")
TOL = 2e-8


def relative_phase(m):
    """The supplied contact acts on material and support at positions x and y."""
    positions = np.arange(N)
    return np.exp(-2j * np.pi * m * (positions[:, None] - positions[None, :]) / N)


@cache
def verify_brake():
    """Check the ordinary signed transfers, with no wrap in the declared domain."""
    positions = np.arange(N)
    for m in MOMENTA:
        initial = np.broadcast_to(
            np.exp(2j * np.pi * m * positions[:, None] / N) / N, (N, N)
        )
        expected = np.broadcast_to(
            np.exp(2j * np.pi * m * positions[None, :] / N) / N, (N, N)
        )
        phase = relative_phase(m)
        np.testing.assert_allclose(abs(phase), 1.0, atol=extended.TOL, rtol=0)
        braked = phase * initial
        np.testing.assert_allclose(braked, expected, atol=extended.TOL, rtol=0)
        readings = np.zeros((N, N), dtype=complex)
        readings[0, m % N] = 1.0
        np.testing.assert_allclose(
            np.fft.fft2(braked, norm="ortho"), readings, atol=extended.TOL, rtol=0
        )


def terminal_lines(output, cold_basis, hot_basis):
    incident = output[..., :, :2]
    cold = cold_basis.conj().swapaxes(-1, -2) @ incident[..., :2, :]
    hot = hot_basis.conj().swapaxes(-1, -2) @ incident[..., 2:, :]
    return np.stack((cold, hot), axis=-3)


def metered(cold, hot, cold_basis, hot_basis, settings, duration, eta, refocused):
    initial = np.full(len(settings), work_store.K0)
    paid = initial - settings
    if np.any(paid < 0) or np.any(paid > work_store.TOP):
        raise ValueError("A receiver gap lies outside the finite switching store")
    # Each hot detector absorbs d calibrated units, and the switch loses d.
    total = np.column_stack((initial, paid + settings))
    np.testing.assert_array_equal(total, np.broadcast_to(initial[:, None], total.shape))
    phases = np.exp(-1j * UNIT * total)
    if refocused:
        phases *= np.exp(1j * UNIT * np.column_stack((initial, paid)))

    free = np.zeros((len(settings), len(cold), 4, 4), dtype=complex)
    free[..., :2, :2] = phases[:, 0, None, None, None] * cold
    free[..., 2:, 2:] = phases[:, 1, None, None, None] * hot
    gate = np.kron(optics.rotation(eta, optics.X_RAIL), optics.IDENTITY)
    output = np.linalg.matrix_power(gate @ free, duration)

    # Test the batched word against the explicit extra store Hilbert space
    # at both edges of the offered gap range.
    for index in {int(settings.argmin()), int(settings.argmax())}:
        gap = int(settings[index])
        levels = work_store.paired_levels(0, gap)
        assert levels == (initial[index], paid[index])
        explicit = work_store.store_block(
            cold, hot, 0, gap, levels, eta, duration, refocused
        )
        np.testing.assert_allclose(output[index], explicit, atol=TOL, rtol=0)
    if not refocused:
        output *= np.exp(1j * UNIT * work_store.K0 * duration)
    return terminal_lines(output, cold_basis, hot_basis)


def scatter(gap, m, settings, duration, mode, area=1.0):
    """Return every receiver, rung and line outcome on both input rails.

    The moving material and cold detector are the initial branch. Upon
    excitation the detector carries independent energy d*UNIT, the material
    is standing, and support carries m. The idle arm bypasses all native
    material periods but uses the same input and terminal selector frames.
    """
    if (
        m not in MOMENTA
        or mode not in MODES
        or duration <= 0
        or duration != int(duration)
    ):
        raise ValueError(
            "Use a guarded winding, declared mode and positive whole exposure"
        )
    duration = int(duration)
    indexed = np.atleast_1d(np.asarray(settings))
    if indexed.ndim != 1 or not len(indexed) or np.any(indexed < 0):
        raise ValueError("A nonempty one-dimensional bank of receiver gaps is required")
    settings = indexed.astype(int)
    if not np.array_equal(settings, indexed):
        raise ValueError("The receiver uses whole optical winding units")

    verify_brake()
    cold, _, cold_basis = extended.lines_and_basis(gap, m)
    hot, _, hot_basis = extended.lines_and_basis(gap, 0)
    if mode == "idle":
        cold = hot = np.broadcast_to(optics.IDENTITY, cold.shape)
    zero = np.zeros_like(settings)
    warmed = zero if mode == "running" else settings
    expected, eta = optics.scatter_blocks(
        cold, hot, cold_basis, hot_basis, zero, warmed, duration, area
    )
    if mode in ("bare", "idle"):
        return expected, eta

    amplitude = metered(
        cold, hot, cold_basis, hot_basis, settings, duration, eta, mode == "refocused"
    )
    np.testing.assert_allclose(amplitude, expected, atol=TOL, rtol=0)
    return amplitude, eta
