"""Resolve the switch by full paid matrices and read occupied sheet modes."""

import numpy as np

from .... import guide
from ... import spatial
from ...packet.bank import profile
from .. import Q, T, bench
from . import ATTEMPTS, SEATS


def projection(array, side, axis, sign, change):
    """Apply the absolute work gate on every normal pitch, including both spins."""
    word = (sign, 0, 0) if axis == 0 else (0, sign, 0)
    pitches = array.phases(word, slip=change == "slip")
    normal = -1 if change == "flip" else 1
    k = [Q*word[0], Q*word[1], 0.]
    blocks = []
    for p in pitches:
        k[2] = p*normal
        h = spatial.spatial(bench.DEPTH, k, spatial.SLOPE)
        h[:SEATS//2, SEATS//2:] *= array.coupling
        h[SEATS//2:, :SEATS//2] *= array.coupling
        blocks.append(h)
    values, states = np.linalg.eigh(blocks)
    cost = side*(T*values + array.fee)
    if np.min(np.minimum(abs(cost), abs(cost-1))) <= bench.WIDTH:
        raise ValueError("Work interval cuts the pointer")
    admitted = (side*values > 0) & (cost > 0) & (cost < 1)
    rows, cols = np.nonzero(admitted)
    if len(rows) != 2 or rows[0] != rows[1] or np.ptp(cost[admitted]) > 1e-11:
        raise ValueError("Expected one spin doublet on one normal pitch")
    basis = states[rows, :, cols].T
    return pitches[rows[0]], basis @ basis.conj().T, cost[admitted].mean()


def signals(array, side, axis, change="common"):
    """Joint admission rates and conditional binary means at the two sheets."""
    if side not in (1, -1) or axis not in (0, 1) or change not in ("common", "flip", "slip"):
        raise ValueError("Unknown source, pitch or coupling")
    neg, pos = [projection(array, side, axis, a, change) for a in (-1, 1)]
    if abs(neg[2]-pos[2]) > 1e-11:
        raise ValueError("The store distinguishes the two carriers")
    w = profile(bench.DEPTH)
    parity = np.r_[w, side*w[::-1]]/np.sqrt(2)
    spin = np.linalg.eigh(guide.SPIN[axis])[1][:, -1]
    inputs = np.kron(parity[:, None], np.column_stack(([1, 0], spin)))
    minus, plus = neg[1] @ inputs, pos[1] @ inputs
    norm = (np.sum(abs(minus)**2+abs(plus)**2, axis=0))/2
    # Positive transverse direction is y for x and minus x for y.
    vertex = np.kron(np.diag(np.repeat([1, -1], bench.DEPTH)),
                     (1-2*axis)*guide.SPIN[1-axis])
    density = np.vdot(minus[:, 0], plus[:, 0])/norm[0]
    currents = np.sum(minus.conj()*(vertex @ plus), axis=0)/norm
    taps = np.array([side*density, 1j*currents[0], -1j*currents[1]])
    remote = np.exp(1j*(pos[0]-neg[0])*side*array.separation)
    # Removal subtracts the missing occupied orbital. The source taps use
    # the in-phase quadrature and the distant taps its quarter turn.
    contrast = side*np.array([taps.real, (remote*taps).imag])/(SEATS*array.period)
    return norm[[0, 0, 1]]/array.period, contrast


def expose(array, rng, side, change="common"):
    rows = []
    for axis in (0, 1):
        admission, contrast = signals(array, side, axis, change)
        passed = rng.binomial(ATTEMPTS, admission, size=contrast.shape)
        positive = rng.binomial(passed, (1+contrast)/2)
        rows.append(np.stack((ATTEMPTS-passed, passed-positive, positive), axis=-1).tolist())
    return rows
