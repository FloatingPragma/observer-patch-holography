"""Forecast every shift and duration of a shared sequence of meetings."""

import math

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .. import clock
from . import cover, phase, paths

ORDER = 16
NODES = (1+cheb.chebpts1(ORDER))/2


def intervals(rows, tag, chart):
    """For each hand, list successive gaps at placement (0,1)."""
    j, k = (3, 3) if tag == '00' else map(int, tag)
    contacts = np.column_stack((chart[rows['start'], :j], chart[rows['home'], k:]))
    if tag != '00':
        np.testing.assert_array_equal(contacts[:, j-1], chart[rows['home'], k-1])
    delta = np.diff(contacts, axis=1, prepend=0., append=1.)
    if np.any(delta < 0):
        raise ValueError('incompatible clock readings')
    return delta


def probabilities(rows, tag, chart, x, y):
    """Node probabilities, with x indexing rows and y indexing columns."""
    c, powers = phase.amplitude(rows, paths.gaps(tag))
    delta = intervals(rows, tag, chart)
    # Time in a selected subset of gaps is b*x + t*y + last.
    turn = powers[:-1, :-1]
    last = turn[:, -1]
    b = turn[:, 0]-last
    t = delta@turn.T-last
    unit = -1j*clock.LOW
    weights = c[:, :-1]*np.exp(unit*last)
    wave = weights[:, :, None]*np.exp(unit*t[:, :, None]*np.asarray(y))
    # Group terms at the three possible frequencies of x before summing.
    parts = np.stack([wave[:, b == k].sum(axis=1) for k in (-1, 0, 1)], axis=1)
    parts[:, 1] += c[:, -1:]*np.exp(unit*clock.RHO)
    result = np.exp(unit*np.outer(x, [-1, 0, 1]))@parts
    loom = abs(c[:, :-1].sum(axis=1)+c[:, -1]*np.exp(unit))**2
    return abs(result)**2, loom


def score(data, chart, x=NODES, y=NODES):
    """One sign per hand. Loom has the same prediction at every placement."""
    out, loom = np.zeros((len(x), len(y))), 0.
    for tag in paths.ROUTES:
        rows = data[tag]
        if len(rows):
            values, fixed = probabilities(rows, tag, chart, x, y)
            out += ((values-(rows['sign'][:, 0, None, None] > 0))**2).sum(axis=0)
            loom += float(((fixed-(rows['sign'][:, 1] > 0))**2).sum())
    return out, loom


def polynomial(values):
    """Interpolate loss at the tensor product of the first-kind nodes."""
    v = cheb.chebvander(2*NODES-1, ORDER-1)
    return np.linalg.solve(v, np.linalg.solve(v, values.T).T)


def bounds(nodes, count, steps=2048, *, link_error=1.e-8):
    """Use curvature to cover each closed grid square, including the diagonal."""
    coef = polynomial(nodes)
    # Unitary turns give ||d^k A|| <= LOW^k along either axis.
    # Allow for both tensor factors and the interpolation of the native score.
    error = (2*(2+2*ORDER)*count*(4*clock.LOW)**ORDER
             / (math.factorial(ORDER)*2**(2*ORDER-1)))
    # Paired-link comparison as in study.evaluate, also for the reverse paths.
    slack = count*40*max(1.e-8, link_error)+error+1.e-6
    threshold = cover.ALLOW+slack
    grid = np.arange(steps+1)/steps
    v = cheb.chebvander(2*grid-1, ORDER-1)
    loss = v@coef@v.T
    reference = loss[-1, 0]
    change = loss-reference
    within = np.minimum.reduce([change[:-1, :-1], change[:-1, 1:],
                                change[1:, :-1], change[1:, 1:]])
    curvature = count*(4*clock.LOW)**2/(4*steps**2)
    i, j = np.nonzero(within <= threshold+curvature)
    feasible = i+j <= steps
    i, j = i[feasible], j[feasible]
    a, b = np.nonzero(change <= cover.ALLOW-slack)
    possible = a+b <= steps
    a, b = a[possible], b[possible]
    if not len(a) or not len(i):
        raise ValueError('missing nominal placement')

    def extent(u, w, extra):
        return dict(earliest_min=float(grid[u.min()]),
                    span_max=float(grid[min(steps-u.min(), w.max()+extra)]),
                    closing_max=float(grid[steps-(u+w).min()]))

    best = b.argmax()
    trial = dict(start=float(grid[a[best]]), span=float(grid[b[best]]),
                 excess=float(change[a[best], b[best]]))
    return dict(reference=float(reference), widest=float(change[0, -1]), example=trial,
                closing=float(change[0, 0]), interpolation=error, slack=slack, grid=steps,
                curvature=curvature, outer=extent(i, j, 1), witnesses=extent(a, b, 0))
