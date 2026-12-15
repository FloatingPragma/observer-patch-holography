"""Reduce the measured two-shear response with the field action on every mode."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from ..depth.readout import LINKS
from ..pair_source import loops, pulse, source
from .....openwave.joint_field.vacuum import CHI, G, H, J


@dataclass(frozen=True)
class Field:
    theta: np.ndarray
    alpha: np.ndarray
    gradient: np.ndarray
    columns: np.ndarray


@dataclass(frozen=True)
class Booking:
    theta: np.ndarray
    positions: np.ndarray
    static: np.ndarray
    shift: np.ndarray
    flips: np.ndarray


def field():
    """Columns are the occupied connector and the two full signed tip writes."""
    chart, d, _ = loops.geometry()
    cols = np.zeros((len(chart.seams), 3))
    cols[:, 0] = loops.route(chart, source.positions(None, -J, 0, 0))
    for k, (a, b) in enumerate(LINKS, 1):
        cols[chart.index[min(a, b), max(a, b)], k] = (1 if a < b else -1)*(J if k == 1 else -J)
    for i, j in product(range(2), repeat=2):
        actual = loops.route(chart, source.positions(None, -J, i, j))
        if not np.array_equal(cols @ [1, i, j], actual):
            raise ValueError("Placement disagrees with reciprocal charge writes")
    return project(chart, d, cols)


def project(chart, d, cols):
    """Split full charge writes into minimum gradients and all transverse modes."""
    curl, area = pulse.faces(chart)
    pulse.certificate(chart, curl)
    grad = d @ splu((d.T @ d).astype(float).tocsc()).solve(d.T @ cols)
    b = H*curl @ diags(1/np.sqrt(area))
    values, axes = np.linalg.eigh((b.T @ b).toarray())
    if abs(values[0]) > 1e-12 or values[1] < 1/400 or values[-1] > 4/3:
        raise ValueError("Frequency certificate and numeric chart disagree")
    lam = values[1:]
    theta = 2*np.arcsin(np.sqrt(lam)/2)
    projected = (axes[:, 1:].T @ (b.T @ cols))/np.sqrt(lam[:, None])
    np.testing.assert_allclose(grad.T@grad+projected.T@projected, cols.T@cols,
                               atol=1e-11, rtol=0)
    return Field(theta, projected*np.sqrt(CHI/np.sin(theta[:, None])), grad, cols)


def booking(data, active):
    """Use a common displaced vacuum at the midpoint of the active writes."""
    bits = tuple(active)
    if bits not in ((0,), (1,), (0, 1)):
        raise ValueError("Choose the left, right or both active contacts")
    words = np.array(list(product((0, 1), repeat=len(bits))))
    columns = np.array(bits)+1
    base = data.gradient[:, 0]
    placements = base[:, None] + data.gradient[:, columns] @ words.T
    static = CHI*np.sum(placements**2, axis=0)
    shift = data.alpha[:, columns] @ (words.T-.5)
    flips = np.array([np.arange(len(words)) ^ (1 << k) for k in reversed(range(len(bits)))])
    return Booking(data.theta, words, static, shift, flips)


def cost(b):
    h = b.theta[:, None]*b.shift
    return b.static + np.sum(b.shift*h, axis=0), h


def independent(data):
    """Keep the original static prices, give each contact its own transverse copy."""
    b = booking(data, (0, 1))
    shift = np.vstack([data.alpha[:, k+1, None]*(b.positions[:, k]-.5) for k in (0, 1)])
    return Booking(np.tile(b.theta, 2), b.positions, b.static, shift, b.flips)


def threshold(b, g=G):
    """Lower bound on the second spectral value by one excluded vector."""
    potential, h = cost(b)
    centre = potential.mean()
    m = potential-b.static
    # Bound the off-diagonal action on the uniform location ray.
    slope = (45/8)*m.mean()
    constant = 5*potential.var()+(15/8)*np.sum(h*h, axis=0).mean()
    split = 1.5*g
    alpha = 1-slope/split
    if alpha <= 0:
        raise ValueError("Excited field bound lost positivity")
    first = alpha/20 - constant/split
    other = 2*g - max(abs(potential-centre)) - 2*max(m) - split
    return float(centre+min(first, other))
