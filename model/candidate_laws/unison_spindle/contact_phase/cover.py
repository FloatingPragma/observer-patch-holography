"""Enclose all angles passing a held square-loss test on the full torus."""

from itertools import product

import numpy as np


ALLOW = .5*np.log(1000)


def margins(form, points, width, cutoff):
    """Lower bound by the tangent of the convex quadratic in the harmonics."""
    v = form.feature(points)
    gradient = 2*v@form.gram
    loss = .5*(v*gradient).sum(axis=1)
    n = len(form.frequencies)
    a, b = gradient[:, :n], gradient[:, n:2*n]
    derivative = (b*v[:, :n]-a*v[:, n:2*n])@form.frequencies
    linear = abs(derivative).sum(axis=1)*width
    delta = abs(form.frequencies).sum(axis=1)*width
    remainder = np.sqrt(a*a+b*b)@(.5*delta**2)
    return loss-cutoff-linear-remainder, loss-cutoff


def cover(form, depth, verbose=False):
    """Dyadic subdivision including all boundaries. Keep unresolved boxes."""
    dimension = len(form.base)
    steps = np.array(list(product((-1, 1), repeat=dimension)))
    h = np.pi
    cells = np.zeros((1, dimension))
    cutoff = form.loss(form.base)+ALLOW
    for _ in range(depth):
        h /= 2
        keep = []
        for batch in np.array_split(cells, 1+len(cells)*len(steps)//4096):
            children = (batch[:, None]+h*steps).reshape(-1, dimension)
            lower, _ = margins(form, children, h, cutoff)
            keep.append(children[lower <= 1.e-7])
        cells = np.vstack(keep)
        if not len(cells):
            raise ValueError('no setting survives despite the explicit reference')
        if verbose:
            print(len(cells), np.round(cells.min(axis=0)-h, 3), np.round(cells.max(axis=0)+h, 3), flush=True)
    return cells, h
