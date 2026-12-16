"""Read the paid stationary line with transfer flags and held-out returns."""

from math import log, sqrt

import numpy as np
from scipy.sparse import bmat, coo_matrix, diags, vstack
from scipy.sparse.linalg import expm_multiply

from ..energy_ports import reader


def ports(edges, weights, price):
    n = len(price)
    index = np.repeat(np.arange(len(weights)), 2)
    entries = (np.sqrt(weights)[:, None]*np.array([1., -1.])).ravel()
    differences = coo_matrix((entries, (index, edges.ravel())), shape=(len(weights), n))
    return vstack((diags(np.sqrt(price)), differences), format="csr")


def taps(j, v):
    """Evolve the actual record amplitudes twice, with no price estimate in the drive."""
    drive = bmat([[None, j.T], [j, None]], format="csr")
    incoming = np.r_[v, np.zeros(j.shape[0])]
    a = expm_multiply(-2j*drive, incoming)
    b = expm_multiply(-2j*drive, a)
    return [float(abs(x[len(v):])**2 @ np.ones(j.shape[0])) for x in (a, b)]


def bank(home, rates):
    n = 2**23
    rng = np.random.default_rng([2026120202, home])
    two = int(rng.binomial(n, rates[0]))
    predicted = reader.line(two, n, .0025)
    four = int(rng.binomial(n, rates[1]))
    a, b = predicted["four"]
    pad = sqrt(log(800)/(2*n))
    return dict(n=n, two=two, four=four, forecast=predicted,
                compatible=bool(a-pad <= four/n <= b+pad))


def read(data, weights, price, v, h):
    j = ports(data.edges, weights, price)
    if abs(j.T @ j-h).sum(axis=1).max() > 1e-12:
        raise ValueError("Detector omits a price")
    rates = taps(j, v)
    arms = {home: bank(home, rates) for home in data.homes}
    return dict(rates=rates, arms=arms)
