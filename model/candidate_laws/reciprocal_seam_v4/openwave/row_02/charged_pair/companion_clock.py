"""Weigh the tagged lower relative to its sharp waits when the packed arm can move."""

from math import asin, pi

import numpy as np
from scipy.linalg import expm

from ....dynamics import Sector
from .meter import EPS, bounds, iv, probability

LAG = 1024
OFFSETS = (1, 4, LAG, 2*LAG)


def clock(f, donor, *, extra=0., sites=(1951, 1948, 1950, 1938), bridge=None):
    """The other six seats are even during every live visit. Their prices cancel."""
    home, ref, left, right = sites
    edges = [(home, ref), (home, left), (left, right)]
    path = Sector(edges, {home: 5, ref: 4, left: 0, right: 0},
                  [donor, -3-f if bridge is None else bridge, f])
    initial = path.launch()
    a, join, cell = path.swaps
    # Transpose the reference and the outer seat through the join.
    odd = (initial-initial[a][join][cell][join][a])/np.sqrt(2)
    signs = np.array([1., -1.])
    launch = (odd[:, None]+odd[join, None]*signs)/2
    labels = np.array(path.words)
    inner = labels[:, path.owners.index(left)]
    source = labels[:, path.owners.index(home)]
    yes = (source == 5) & (inner == 0)
    inside = (inner == 5) | (labels[:, path.owners.index(right)] == 5)

    def reports(v):
        # Both signed initial outcomes, both terminal signs, zero for every miss.
        x, y = v[yes], v[join][yes]
        scores = []
        for pulse in (1, -1j):
            plus = abs(x+pulse*y)**2/2
            minus = abs(x-pulse*y)**2/2
            scores.append((plus-minus).sum(axis=0) @ signs)
        return complex(*scores)

    live = expm(-1j*(path._generator([2])+np.diag(extra*inside)))
    wait = np.exp(-1j*path.electric)
    banks = []
    for outer in (False, True):
        start = launch[cell] if outer else launch
        rates = []
        for n in OFFSETS:
            p = np.linalg.matrix_power(live, n) @ start
            q = wait[:, None]**n*start
            z = reports(p[cell] if outer else p)*reports(q[cell] if outer else q).conjugate()
            rates.append([.5+z.real/4, .5+z.imag/4])
        banks.append(np.round(rates, 11).tolist())
    return banks


def shift(rates):
    """Read the high-phase root on the calibrated short splitting branch."""
    if np.shape(rates) != (2, 4, 2):
        raise ValueError("Both sharp starts required")
    for p in np.ravel(rates):
        probability(p)
    product = 1.
    error = 0.
    for row in rates:
        z, t = 4*(np.array(row[-2:])-.5) @ np.array([1, 1j])
        delta = z*z-t
        eps = 6*EPS
        if abs(delta) < .015 or abs(z) > 1+eps:
            raise ValueError("Unresolved frequency pair")
        centre = np.sqrt(delta/abs(delta))
        c = (z*centre.conjugate()).real
        if c < 0:
            centre, c = -centre, -c
        if not .4 < c < .993:
            raise ValueError("Outside resolved band")
        product *= centre*complex(c, np.sqrt(1-c*c))
        phase_error = asin((3+eps)*eps/abs(delta))/2+1e-12
        error += phase_error+9*(phase_error+eps)+1e-11
    angle = np.angle(product)
    if abs(angle)+error >= pi:
        raise ValueError("Unresolved joint phase")
    return bounds((iv.mpf(angle)+iv.mpf([-error, error]))/(2*LAG))
