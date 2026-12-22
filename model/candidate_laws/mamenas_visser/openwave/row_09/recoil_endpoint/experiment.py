"""Native signed pair amplitudes and joint Fourier/clock detector."""

from itertools import product
from math import comb, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.executable_model.carrier import federation
from ...row_30.native_record.routing import owner_ring
from ..native_energy_transfer.__main__ import references


def native():
    rays, levels = references()[0][0]
    g, e, f = rays.T
    swap = np.column_stack(
        [np.eye(36)[:, 6 * y + x] for x, y in product(range(6), repeat=2)]
    )
    branches = []
    for sign, s in ((1, 0), (-1, sqrt(2))):
        comparison = (np.eye(36) + sign * swap) / 2
        ops = candidate.pair_kraus(candidate.seam_kraus((0, 1), s))
        active = [op @ comparison for op in ops]
        # The other nonzero Kraus sectors have zero restriction on these actual stocks.
        for k in active[1:]:
            if any(np.linalg.norm(k @ np.kron(x, g)) > 1e-13 for x in (g, e, f)):
                raise ArithmeticError("unobserved sector branch")
        branches.append(active[0])
    coeffs = []
    for key, u in (("e", e), ("f", f)):
        before = np.kron(u, g)
        moved = np.kron(g, u)
        coeffs.append(
            [
                [np.vdot(after, k @ before) for after in (before, moved)]
                for k in branches
            ]
        )
    arrays = np.array(coeffs)
    if np.max(abs(abs(arrays) ** 2 - 0.25)) > 1e-13:
        raise ArithmeticError("incomplete local signed transfer")
    ratio = arrays[0, :, 1] / arrays[1, :, 0]
    return rays, levels, branches, ratio


def geometry(n):
    board = federation(0)
    ring = owner_ring(board, n)
    pairs = [(12 * j, 12 * j + 1) for j in ring]
    assert all(b in board.neighbours[a] for a, b in pairs)
    return list(ring), pairs


def wave(n, winding):
    return np.exp(2j * np.pi * winding * np.arange(n) / n) / np.sqrt(n)


def selection(n, arm):
    # The coarse counts never reveal the position of the accepted e or g.
    out = np.zeros((2, n))
    if arm == "ordinary":
        out[0, 0] = 1.0
    else:
        for t in range(n):
            f = comb(n - 1, t) / 2 ** (n - 1)
            if arm == "cold":
                out[0, t] = f
            else:
                out[:, t] = f / 2
    return out


def recoil(n, signs, source, ratio, read_phase, arm):
    # On an accepted record the daughter-hole and collector-mark locations
    # coincide. This amplitude is obtained after projecting the actual native pair outputs.
    chosen = np.asarray(signs, dtype=int)
    if arm == "single_address":
        source = np.eye(n, dtype=complex)[0]
    v = source * ratio[chosen]
    if arm != "raw_frame":
        v *= np.where(chosen, -np.exp(-1j * read_phase), 1)
    bins = (np.arange(n)[:, None] + np.arange(n)[None, :]) % n
    if arm in ("address_read", "incoherent"):
        # The unread projective address meter removes off-diagonal blocks.
        # An incoherent source has the same diagonal before the comparisons.
        density = np.diag(abs(v) ** 2)
        kernel = np.fft.fft(np.eye(n)) / n
        probs = (kernel @ density @ kernel.conj().T).diagonal().real[bins]
    else:
        coeff = np.fft.fft(v) / (n)
        probs = abs(coeff[bins]) ** 2
    if not np.isclose(probs.sum(), 1, rtol=0, atol=3e-13):
        raise ArithmeticError("joint Fourier effects failed completeness")
    return probs


def level_law(rays, arm):
    # A complete spectral measurement on the actual one-mark polarizations.
    e, f = rays[:, 1], rays[:, 2]
    pulse = np.eye(6, dtype=complex) - np.outer(e - f, (e - f).conj())
    state = pulse @ e if arm == "energy_pulse" else e
    probabilities = abs(rays.conj().T @ state) ** 2
    return np.r_[probabilities, max(0.0, 1 - probabilities.sum())]
