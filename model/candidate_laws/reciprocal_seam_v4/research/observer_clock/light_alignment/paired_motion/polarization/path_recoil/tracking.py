"""Check isolation over whole phase segments by enclosing the gaps between grid points."""

import numpy as np
from scipy.linalg import eigh

from . import counter


def speed(ports, k):
    """Norm bound on dQ(uk)/du including attempts that reach a reflection."""
    p = ports.directions @ k
    return np.sqrt(ports.limit*(ports.weights @ p**2))/2


def sample(ports, k):
    s = counter.constant(ports)
    q = counter.coupled(ports, k)
    values, a = eigh((q.conj().T @ q).toarray(), subset_by_index=[0, 3])
    if values[0] < -1e-12 or np.max(abs(values[::2]-values[1::2])) > 1e-12:
        raise ValueError("Check the two paired lines")
    a = a[:, :2]
    if np.linalg.norm(k) == 0:
        low, b = 0., s
    else:
        low = np.sqrt(values[1])
        b = np.linalg.qr(q @ a)[0]
    rho = min(np.linalg.svd(s.conj().T @ frame, compute_uv=False)[1] for frame in (a, b))
    return np.array([low, np.sqrt(values[2]), rho])


def envelope(values, distance):
    low, high, rho = values.T
    gap = high-low-2*distance
    if np.min(gap) <= 0:
        raise ValueError("The sampled gaps do not certify a continuous pair")
    leak = np.sqrt(4*distance*(low+distance)/(high**2-low**2))
    overlap = rho*np.sqrt(1-leak**2)-np.sqrt(np.maximum(0., 1-rho**2))*leak
    if np.min(overlap) <= 0:
        raise ValueError("The resting projection could lose the moving pair")
    return dict(gap=np.min(gap), overlap=np.min(overlap), step=distance)


def follow(ports, k, divisions=32):
    grid = np.linspace(0., 1., divisions+1)
    values = np.array([sample(ports, u*k) for u in grid])
    return dict(divisions=divisions, first=values[0], last=values[-1],
                **envelope(values, speed(ports, k)/(2*divisions)))
