"""Finite transfer-matrix checks. Imaginary length never calibrates a clock."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

from .law import ANGLE, ORDER, electric


@dataclass(frozen=True)
class Path:
    attenuation: float
    phase_error: float
    coefficients: np.ndarray
    paired: np.ndarray


def path(factors, twist, background):
    """Compare exterior traces to the large-root expansion on a short path."""
    h = len(twist)//2
    product = np.eye(2*h)
    for factor in factors:
        product = factor @ product
    roots = np.linalg.eigvals(twist[:, None]*product)
    large = roots[abs(roots) > 1]
    if len(large) != h:
        raise ArithmeticError("Transfer split unresolved")
    # Descending coefficients of product(z + lambda) give the traces in
    # increasing particle number. Avoid this diagnostic on long paths.
    coefficients = np.poly(-roots)*background
    amplitude = np.prod(large)*background
    one_side = np.poly(-1/large)
    paired = abs(amplitude)*np.convolve(one_side[::-1], one_side.conj())
    return Path(float(1/min(abs(large))), float(abs(amplitude/abs(amplitude)-1)),
                coefficients, paired)


def histories(t, mass, p, kappa, width):
    """All two-step paths and gauge twists for an open pair at nonzero mixing."""
    h = len(t)
    receiver = np.tile(np.arange(h) >= h//2, 2)
    b = np.block([[t, mass*np.eye(h)], [mass*np.eye(h), -t]])
    base = expm(-width*b)
    kernel = expm(-width*kappa*electric())[:, 0]
    for link in range(ORDER):
        rotation = np.exp(1j*ANGLE*p*link*receiver)
        other = rotation[:, None]*base*rotation.conj()
        for theta in range(ORDER):
            twist = np.exp(1j*ANGLE*p*theta*receiver)
            background = np.exp(-1j*ANGLE*p*theta*(h//2))
            weight = kernel[link]*kernel[(-theta-link) % ORDER]
            yield weight, path([base, other], twist, background)
