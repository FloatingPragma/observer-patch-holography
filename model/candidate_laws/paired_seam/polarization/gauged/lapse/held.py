"""Finite pilot readings with the charged occupations and link fluxes held."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from ...law import Law
from .path import Train


def observe(t, rates, source, tick):
    """Average two spins in both launch parities. Keep the complete sphere."""
    h = t.shape[0]
    if (rates.shape != (h//2,) or not np.all((0 < rates) & (rates <= 1))
            or not .014 <= tick <= .016 or source not in range(h//2)):
        raise ValueError("Invalid source, rates or tick")
    w = diags(np.tile(np.sqrt(rates).repeat(2), 2))
    b = w @ Law().matter(t, "weak", np.full(h//2, 2)) @ w
    launch = np.zeros((2*h, 4), complex)
    ix = 2*source+np.array([0, 1, h, h+1])
    launch[ix, np.arange(4)] = 1.
    # Retain only the four local rows at the end of each group of eight.
    local = []
    for _ in range(5):
        history = expm_multiply(-1j*tick*b, launch, start=0, stop=8, num=9)
        local.append(history[1:, ix, :])
        launch = history[-1].copy()
    u = np.concatenate(local)
    y = 2*np.sum(u[:, :2].conj()*u[:, 2:], axis=1).imag
    tilt = (y[:, 2:].sum(axis=1)-y[:, :2].sum(axis=1))/4
    loss = 1-np.sum(abs(u)**2, axis=(1, 2))/4
    return Train(tuple(tilt[:29:2].tolist()), tuple(loss[1::2].tolist()))
