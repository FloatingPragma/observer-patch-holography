"""Harmonic continuation of reunion readings from the 20 receiving homes."""

from functools import lru_cache
from math import exp, sqrt

import numpy as np
from scipy.special import hyp2f1
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.distance import pdist

from . import outside

RAW = 3 * sqrt(5) - 6
SQUARES = (1, (3 + sqrt(5)) / 6, 2 / 3, 1 / 3, (3 - sqrt(5)) / 6, 0)
P = outside.PAIRS


@lru_cache(maxsize=1)
def distances():
    g = outside.contacts()
    adj = np.array([[j in g[i] for j in range(20)] for i in range(20)])
    assert np.array_equal(adj, adj.T) and np.all(adj.sum(axis=0) == 3)
    d = shortest_path(adj, unweighted=True).astype(int)
    assert np.max(d) == 5
    d.setflags(write=False)
    return d


@lru_cache(maxsize=1)
def gram():
    """Direction cosines in any common frame. No simulator coordinates."""
    d = distances()
    g = 2 * np.take(SQUARES, d) - 1
    # Certify the calibration against the first nonconstant eigenspace.
    eig, axes = np.linalg.eigh(3 * np.eye(20) - (d == 1))
    np.testing.assert_allclose(eig[1:4], 3 - sqrt(5), rtol=0, atol=1e-12)
    assert eig[4] > 1
    np.testing.assert_allclose(
        g, (20 / 3) * axes[:, 1:4] @ axes[:, 1:4].T, rtol=0, atol=1e-12
    )
    g.setflags(write=False)
    return g


def cosines(pair):
    i, j = pair
    s = distances()[i, j]
    if s == 0 or s == 5:
        raise ValueError("A split away from the centre is required")
    return (gram()[i] + gram()[j]) / (2 * sqrt(SQUARES[s]))


def second(x):
    return (3 * x * x - 1) / 2


def round_field(separation, k):
    """First and second moments of the isotropic rim hit, regular at zero."""
    if k > 1:
        raise ValueError("The chosen radius is beyond the equator")
    r2 = SQUARES[separation]

    def radial(l, x):
        return x ** (l / 2) * hyp2f1(l / 2, 1 + l / 2, 1.5 + l, k * x)

    return np.array([radial(l, r2) / radial(l, 1.0) for l in (1, 2)])


def system(z):
    """Nonclosing payment Laplacian with a terminal price on each closing move."""
    if not 0 < z <= 1:
        raise ValueError("Invalid relative closing rate")
    h = np.zeros((len(P), len(P)))
    b = np.zeros((len(P), 20))
    ids = {p: k for k, p in enumerate(P)}
    for k, (i, j) in enumerate(P):
        for source, other in ((i, j), (j, i)):
            for target in outside.contacts()[source]:
                if target == other:
                    b[k, target] += z
                else:
                    h[k, ids[tuple(sorted((target, other)))]] -= 1
        h[k, k] = b[k].sum() - h[k].sum()
    assert np.array_equal(h, h.T)
    return h, b


@lru_cache(maxsize=2)
def hit(shared):
    h, b = system(1.0 if shared else exp(-1 / 32))
    y = np.linalg.solve(h, b)
    assert y.min() > 0 and np.abs(y.sum(axis=1) - 1).max() < 2e-13
    assert np.abs(h @ y - b).max() < 1e-13
    y.setflags(write=False)
    return y


def signal(pair, receiver):
    x = cosines(pair)[receiver]
    return np.array([x, second(x)])


def profile(shared):
    """Verify every orientation before returning one forecast per depth."""
    y = hit(shared)
    moments = {}
    for k, (i, j) in enumerate(P):
        s = distances()[i, j]
        if s == 5:
            continue
        x = cosines((i, j))
        m = np.array([y[k] @ x, y[k] @ second(x)])
        np.testing.assert_allclose(m, moments.setdefault(int(s), m), atol=1e-12, rtol=0)
    return moments


def distinguish(shared):
    """Separation of exact response vectors, with and without the second moment."""
    y = hit(shared)
    dipole = y @ gram()
    quadrupole = y @ second(gram())
    at = np.array([distances()[i, j] for i, j in P])
    # Each column is a projection onto one reported home bearing.
    together = np.column_stack((dipole, quadrupole))
    return dict(
        first=int(np.sum(pdist(dipole, "chebyshev") < 1e-12)),
        first_two=float(pdist(together, "chebyshev").min()),
        centre=float(pdist(quadrupole[at == 5], "chebyshev").min()),
        interior=float(pdist(dipole[at < 5], "chebyshev").min()),
    )


def warp_ratio(profile_, start, end):
    """Positive excess excludes monotone area for this scalar diffusion."""
    x, y = profile_[end] / profile_[start]
    return float(y - x ** sqrt(3))
