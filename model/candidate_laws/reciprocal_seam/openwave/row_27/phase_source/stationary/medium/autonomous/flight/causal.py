"""Finite-duration retarded integrals of the weak projected receiver, including coherent transients."""

from itertools import product
import numpy as np


def evolve(h, q, initial, t, nu, weights):
    """Pulse applied from t[0] through t. No stationary projection on the input.

    The perturbing generator is -m(t) Q in the rotating frame.
    The incoming magnetic amplitude m(t) has positive analytic frequencies nu.
    Integrate i[Q,rho(t)] from the start of the record to every readout.
    """
    e, v = np.linalg.eigh(h)
    rho = v.T @ initial @ v
    dip = v.T @ q @ v
    delta = e[:, None] - e[None, :]
    current = 1j * delta * dip
    ph = np.exp(-1j * delta[:, :, None] * (t - t[0]))
    modes = np.exp(-1j * np.outer(t, nu))
    # Integral from t0 to t of m(s) exp(i Delta (s-t0)).
    factor = weights[None, None, :] / (1j * (delta[:, :, None] - nu[None, None, :]))
    primitive = (factor @ modes.T) * ph.conj() - (factor @ modes[0])[:, :, None]
    out = np.zeros(len(t), complex)
    for i, j, k in product(range(3), repeat=3):
        left = dip[i, k] * rho[k, j] * primitive[i, k]
        right = rho[i, k] * dip[k, j] * primitive[k, j]
        out += 1j * current[j, i] * ph[i, j] * (left - right)
    return out
