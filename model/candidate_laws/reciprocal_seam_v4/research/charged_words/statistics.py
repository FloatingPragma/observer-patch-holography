"""Spatial and exchange comparisons against identical storage, keeping the fields."""

import numpy as np

from .words import group


def sign(state):
    """Swapping all corresponding leaves transposes the two address indices."""
    return float(np.vdot(state, state.T).real)


def reports():
    w = group()
    a, _ = w.prepare(1)
    b, _ = w.prepare(1, w.second)
    aligned = np.outer(a, a)
    opposite = np.outer(a, b)
    selected = (opposite-opposite.T)/np.sqrt(2)
    if abs(np.vdot(a, b)) > 1e-12:
        raise ValueError("Need orthogonal preparations")
    # Trace the terminal field if its assignment was copied before exchange.
    pinched = float(np.sum(abs(np.diag(aligned))**2))
    return dict(turn=float(np.vdot(a, w.z @ a).real), aligned=sign(aligned),
                opposite=sign(opposite), antisymmetric=sign(selected), marked=pinched,
                extra_turn=float(np.vdot(aligned, w.z @ aligned.T).real))
