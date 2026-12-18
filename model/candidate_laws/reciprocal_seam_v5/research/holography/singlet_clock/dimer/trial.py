"""Find candidate spectral lines and generate witnesses. The enclosure is separate."""

import numpy as np
from scipy.sparse import bmat, csc_matrix, eye
from scipy.sparse.linalg import splu

# Centres from exploratory finite sections, ordered by increasing return price.
SEEDS = {(4, 1): (.97235, .99115), (5, 1): (.98362, 1.00653),
         (4, 3): (1.05622, 1.1119), (4, -1): (.86124, .88003)}


def support(radius):
    return 2*radius+np.arange(-6, 8)


def columns(walk, seed, radius):
    u = walk.matrix(radius)
    identity = eye(u.shape[0], format="csc")
    z = np.exp(-1j*seed)
    x = np.zeros(u.shape[0], complex)
    x[2*radius+2] = 1
    lu = splu(u-z*identity)
    for _ in range(7):
        x = lu.solve(x)
        x /= np.linalg.norm(x)
    price = -np.angle(np.vdot(x, u @ x))
    z = np.exp(-1j*price)
    # Derivative in the gauge with zero overlap against the line.
    augmented = bmat([[u-z*identity, csc_matrix(x[:, None])],
                      [csc_matrix(x.conj()[None, :]), None]], format="csc")
    w = splu(augmented).solve(np.append(-(walk.matrix(radius, derivative=1) @ x), 0))[:-1]
    return price, x, w


def inverse(walk, z, radius, rank):
    """Approximate the free inverse and lift the smallest singular directions."""
    u = walk.matrix(radius)
    v = walk.matrix(radius, separate=True)
    core = support(radius)
    source = (u-v)[:, core].toarray()
    g = splu(v-z*eye(u.shape[0], format="csc")).solve(source)
    a, _, b = np.linalg.svd(np.eye(len(core))+g[core])
    return g, a[:, -rank:], b[-rank:]
