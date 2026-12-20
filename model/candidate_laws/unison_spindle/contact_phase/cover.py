"""Enclose all angles passing a held square-loss test on the full torus."""

from itertools import product

import numpy as np


ALLOW = .5*np.log(1000)


def margins(forms, cells, h, limit):
    """Sum the tangents in the harmonic coordinates before bounding the slope."""
    loss = np.zeros(len(cells))
    gradient = np.zeros_like(cells, dtype=float)
    remainder = np.zeros(len(cells))
    for form in forms:
        v = form.feature(cells)
        g = 2*v@form.gram
        loss += .5*(v*g).sum(axis=1)
        n = len(form.frequencies)
        a, b = g[:, :n], g[:, n:2*n]
        gradient += (b*v[:, :n]-a*v[:, n:2*n])@form.frequencies
        delta = abs(form.frequencies).sum(axis=1)*h
        remainder += np.sqrt(a*a+b*b)@(.5*delta**2)
    return loss-limit-abs(gradient).sum(axis=1)*h-remainder, loss-limit


def cover(forms, depth, *, positive=False, slack=0.):
    """Dyadic subdivision including all boundaries. Keep unresolved boxes."""
    dimension = len(forms[0].base)
    steps = np.array(list(product((-1, 1), repeat=dimension)))
    h = np.pi
    cells = np.full((1, dimension), h if positive else 0.)
    cutoff = sum(f.loss(f.base) for f in forms)+ALLOW+slack
    for _ in range(depth):
        h /= 2
        keep = []
        for batch in np.array_split(cells, 1+len(cells)*len(steps)//4096):
            children = (batch[:, None]+h*steps).reshape(-1, dimension)
            lower, _ = margins(forms, children, h, cutoff)
            keep.append(children[lower <= 1.e-7])
        cells = np.vstack(keep)
        if not len(cells):
            raise ValueError('no setting survives despite the explicit reference')
    return np.column_stack((cells.min(axis=0)-h, cells.max(axis=0)+h))
