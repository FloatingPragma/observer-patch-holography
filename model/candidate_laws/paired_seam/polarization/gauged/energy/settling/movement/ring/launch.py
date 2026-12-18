"""Specify the five detector preparations before opening their responses."""

import numpy as np

from .....law import prices
from ...words import STRENGTH
from .world import COUNTS, WORDS


def fourier():
    return np.exp(2j*np.pi*np.outer(np.arange(5), np.arange(5))/5)/np.sqrt(5)


def prepare(net, final, w, *, tilt=True):
    """Use a local two-level rotation and a real pure loop preparation."""
    mix = STRENGTH[6]*abs(final[0].counter)
    angles = .5*np.arctan2(np.sqrt(net.on_site[list(w.rim.ring), 0]), mix)
    if not tilt:
        angles[:] = 0.
    columns = []
    fields = []
    y = np.stack((np.cos(angles), -np.sin(angles)), axis=1).ravel()
    modes = np.prod(np.where(WORDS, y[None, :], 1.), axis=1)
    for j in range(5):
        allowed = (COUNTS.max(axis=1) == 1) & (COUNTS[:, j] == 0)
        links = w.electric[np.flatnonzero(allowed)[0]]
        shift = np.roll(np.eye(13), 1, axis=0)
        field = np.diag(prices()[links].sum(axis=1))-.5*(shift+shift.T)
        _, vectors = np.linalg.eigh(field)
        loop = abs(vectors[:, 0])
        columns.append(np.kron(modes*allowed, loop))
        fields.append(loop.tolist())
    raw = np.column_stack(columns)
    # A vacancy steps forward when an occupation steps back. Across the
    # last link it passes three other occupations. Use the supplied spin
    # frames of the contacts without consulting the many-body response.
    edge = w.up_links.copy()
    edge[-1] *= -1
    if np.any(abs(edge) < 1e-8):
        raise ValueError("The chosen reference link does not resolve a phase")
    phases = np.angle(edge)
    frame = np.r_[0., np.cumsum(phases-phases.mean())[:-1]]
    localized = raw*np.exp(1j*frame)
    if np.linalg.norm(localized.conj().T @ localized-np.eye(5)) > 1e-11:
        raise ArithmeticError("The five launch modes must be orthogonal")
    return localized, {"angles": angles.tolist(), "loops": fields, "frame": frame.tolist()}
