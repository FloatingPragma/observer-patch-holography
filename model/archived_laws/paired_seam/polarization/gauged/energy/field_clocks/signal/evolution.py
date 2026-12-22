"""Electric launch and local phase signs at the other end of the three faces."""

from math import ceil, factorial

import numpy as np
from scipy.sparse import eye

from .operator import DIM, ORDER


def launch(end):
    """Columns are a blank sender and a sender adding three units around its rim."""
    if end not in (0, 2):
        raise ValueError("Choose the receiving end")
    states = np.zeros((ORDER, ORDER, ORDER, 2))
    for j in range(2):
        states[0, 0, 3*j, j] = states[1, 0, 3*j, j] = 1/np.sqrt(2)
    return (states if end == 0 else states.swapaxes(0, 2)).reshape(DIM, 2)


def evolve(h, ticks, inputs):
    """Taylor approximation with step norm at most three."""
    diag = h.diagonal()
    h = h-(diag.max()+diag.min())/2*eye(DIM, format="csr")
    steps = max(1, ceil(ticks*float(abs(h).sum(axis=1).max())/3))
    if (not 0 < ticks <= 500 or steps > 500 or
            steps*3**29/factorial(29) > 1e-13):
        raise ValueError("Outside the propagation bound")
    k = (-1j*ticks/steps)*h
    current = inputs.astype(complex)
    for _ in range(steps):
        acc = current
        for i in range(28, 0, -1):
            acc = current+(k @ acc)/i
        current = acc
    gram = current.conj().T @ current-inputs.conj().T @ inputs
    if np.linalg.norm(gram) > 1e-10:
        raise ArithmeticError("Loss of norm in propagation")
    return current


def signs(y, end):
    """Trace out both other faces. All other outcomes contribute zero."""
    states = np.moveaxis(y.reshape(ORDER, ORDER, ORDER, 2), end, 0)
    z = 2*(states[0].conj()*states[1]).sum(axis=(0, 1))
    return np.stack((z.real, z.imag), axis=1)
