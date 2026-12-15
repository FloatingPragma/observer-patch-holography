"""Neutral work stores with compact energy support and a reversible shift."""

import numpy as np

from . import bank as b


def calibration(argument):
    """Cosine moment of cos²(πx/2) for -1 ≤ x ≤ 1."""
    u = argument/np.pi
    return np.sinc(u)+.5*(np.sinc(u-1)+np.sinc(u+1))


def coherence(difference, width):
    """Inner product of two translated pointer packets."""
    if not width > 0:
        raise ValueError("Positive pointer width required")
    x = np.minimum(abs(difference)/(2*width), 1.)
    return np.where(x < 1., (1-x)*np.cos(np.pi*x)+np.sin(np.pi*x)/np.pi, 0.)


def deposit(signal, side, offsets, width):
    """Two-chirality capture probabilities and the shared detector matrix."""
    # The detector uses the same internal profile as the source. Both overlaps
    # occur in each amplitude, so the discarded amplitude costs the squared weight.
    low = np.argmin(signal.energy, axis=1)
    pick = np.arange(len(low)), low
    spill = signal.weights.copy()
    spill[pick] = 0.
    if spill.sum(axis=1).max() > 1e-14:
        raise ValueError("Aperture needs the other bands")
    energy = signal.energy[pick]
    survival = signal.select[pick]
    motion = np.einsum("ki,ijl,l->kj", signal.motion, b.guide.SPIN, b.PLUS)
    spinor = motion/(2*energy[:, None])
    common = signal.weights[pick]*b.ENVELOPE/np.sqrt(2*signal.admit)
    kernel = coherence(energy[:, None]-energy[None, :], width)

    def columns(shift, elapsed, standing):
        k = signal.pitch+b.OFFSETS[:, 2]
        phase = np.exp(2j*np.pi*shift*k-1j*side*elapsed*energy)
        factor = common*phase*b.collector(signal.n, signal.pitch, standing)
        return np.hstack([factor[:, None]*(survival[:, None]*b.PLUS-1j*j*spinor)
                          @ b.TAPS.conj().T for j in (1, -1)])

    shared = columns(np.sign(signal.pitch)*side/4, b.SIZE, True)[:, :2]
    all_modes = np.hstack([shared, *(columns(x, t, False) for x, t in offsets)])
    summed = kernel @ all_modes
    density = shared.T @ summed[:, :2].conj()
    rates = np.sum(all_modes[:, 2:].conj()*summed[:, 2:], axis=0).real
    return rates.reshape(-1, 2, 3), density


def coincidences(one, two, side):
    """Average the two-port determinant over independent single-charge releases."""
    # Each launch contributes a rank-one update before the store is traced.
    # Only the mixed term of the determinant survives averaging. A single
    # launch cannot supply two particles even when its mean has rank two.
    cross = (np.trace(one)*np.trace(two)-np.trace(one @ two)).real
    return np.array([[.25 + .5*side*(j*np.trace(one)+k*np.trace(two)).real + j*k*cross
                      for k in (0, 1)] for j in (0, 1)])


def flight(n, side, width, **options):
    forward, one = deposit(b.bank(n, b.FLIGHT, **options), side,
                           [(0, 0), (side/4, b.SIZE), (-side/4, b.SIZE)], width)
    _, two = deposit(b.bank(n, -b.FLIGHT, **options), side, [], width)
    joint = coincidences(one, two, side)
    singles = np.column_stack((one.diagonal().real, two.diagonal().real))
    return .5+side*forward, joint, singles
