"""Audit charge readings by solving the network equations directly in home space."""
from functools import lru_cache

import numpy as np


@lru_cache(maxsize=2)
def inverse(edges):
    d = np.asarray(edges)
    n = len(d)
    matrix = d@d.T+np.ones((n, n))/n
    result = np.linalg.solve(matrix, np.eye(n))-np.ones((n, n))/n
    np.testing.assert_allclose(d@d.T@result, np.eye(n)-1/n, atol=1.e-11, rtol=0.)
    return result


def compare(sites, loads, d, g, closing, opening, expected):
    """The source is one moving unit. The return is its minimum norm contact flow."""
    x = np.zeros_like(loads, dtype=float)
    x[np.arange(len(sites)), sites] = 1.
    z = loads.copy()
    z[x != 0] = 0
    z = z-z.mean(axis=0)
    x -= x.mean(axis=0)
    phi, psi = x@g, z@g
    norm = np.sum(z*psi)
    if norm > 1.e-16:
        phi -= np.sum(x*psi)/norm*psi
    flow = phi@d
    power = np.sum(flow**2)
    if power < 1.e-16:
        if expected is not None:
            raise ValueError('stationary path received an estimate')
        return
    if expected is None:
        raise ValueError('missing electric reading')
    answer = [np.sum(flow*y)/power for y in (closing, opening)]
    np.testing.assert_allclose(answer, expected['q'], rtol=1.e-8, atol=1.e-8)
    np.testing.assert_allclose(3/power, expected['se']**2, rtol=1.e-8)
