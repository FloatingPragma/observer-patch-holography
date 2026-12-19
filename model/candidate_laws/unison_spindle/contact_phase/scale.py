"""Bounds when the same calibrated hand runs through both stations' appointments."""

from itertools import product

import numpy as np

from .. import clock
from . import cover, paths, phase

GROUPS = (('13',), ('12',), ('23',), ('11', '22', '33', '00'))
REVERSE = ('21', '31', '32')
TURN = 2*np.pi


def profile(arm, exposures, setting):
    """Specify four durations in angular units. Include repeats after a crossing."""
    if arm == 0:
        progression = np.eye(4)[list(exposures)]
        last = clock.RHO*progression.sum(axis=0)
        return np.vstack((progression, last))@setting
    return np.r_[np.zeros(len(exposures)), setting[list(exposures)].sum()]


def reduce_form(form, exposures, arm):
    """Substitute gap durations into frequencies before enclosing any clock reading."""
    if arm == 0:
        slots = np.eye(4)
    else:
        # Only the sum of opening and closing doublet phases can be seen.
        slots = np.eye(4)[:, :3]
    change = np.column_stack([profile(arm, exposures, col) for col in slots.T])
    freq = form.frequencies@change
    base = clock.LOW*slots[0]
    if arm == 0:
        return phase.Form(freq, form.gram, base)
    high = change[-1]
    # The triplet is stopped. All rows have frequency zero or the total doublet.
    if not np.all((freq == form.frequencies[:, -1:]*high)):
        raise ValueError('wrong doublet frequency')
    c = form.frequencies[:, -1]
    basis = np.zeros((2*len(c)+1, 3))
    basis[:len(c), 0] = abs(c)
    basis[:len(c), -1] = 1-abs(c)
    basis[len(c):-1, 1] = c
    basis[-1, -1] = 1
    return phase.Form(high[None], basis.T@form.gram@basis, base)


def batch(forms, cells, h, limit):
    """One tangent in the harmonic coordinates for each path class."""
    loss = np.zeros(len(cells))
    gradient = np.zeros_like(cells)
    remainder = np.zeros(len(cells))
    for f in forms:
        v = f.feature(cells)
        g = 2*v@f.gram
        loss += .5*(v*g).sum(axis=1)
        n = len(f.frequencies)
        a, b = g[:, :n], g[:, n:2*n]
        gradient += (b*v[:, :n]-a*v[:, n:2*n])@f.frequencies
        delta = abs(f.frequencies).sum(axis=1)*h
        remainder += np.sqrt(a*a+b*b)@(.5*delta**2)
    return loss-limit-abs(gradient).sum(axis=1)*h-remainder, loss-limit


def measures(lo, hi, arm):
    """Enclose absolute durations and their fractions of the stationary period."""
    total_lo = lo.sum(axis=1)
    total_hi = np.minimum(hi.sum(axis=1), TURN)
    ranges = [(total_lo, total_hi)]

    def select(index):
        a = lo[:, index].sum(axis=1)
        b = hi[:, index].sum(axis=1)
        ranges.append((a, np.minimum(b, TURN-(total_lo-a))))
        num = ranges[-1][1]
        lower = a/np.maximum(a+hi.sum(axis=1)-b, 1.e-14)
        other = np.maximum(0., total_lo-a)
        upper = np.divide(num, num+other, out=np.ones_like(num), where=num+other > 0)
        ranges.append((lower, upper))

    select([0])
    select([1])
    select([2])
    select([1, 2])
    if arm == 0:
        select([3])
        select([1, 2, 3])
    return np.array([[a.min(), b.max()] for a, b in ranges])


def enclose(forms, arm, depth=12, verbose=False):
    """Cover the closed positive simplex. Skip boxes enclosed by surviving witnesses."""
    dimension = len(forms[0].base)
    steps = np.array(list(product((-1, 1), repeat=dimension)))
    limit = sum(f.loss(f.base) for f in forms)+cover.ALLOW
    h = np.pi
    cells = np.full((1, dimension), h)
    witness = measures(forms[0].base[None], forms[0].base[None], arm)
    for level in range(depth):
        h /= 2
        keep = []
        for batch_in in np.array_split(cells, 1+len(cells)*len(steps)//2048):
            children = (batch_in[:, None]+h*steps).reshape(-1, dimension)
            children = children[children.sum(axis=1) <= TURN+dimension*h+1.e-12]
            if not len(children):
                continue
            lower, exact = batch(forms, children, h, limit)
            survived = children[(exact <= -1.e-7) & (children.sum(axis=1) <= TURN)]
            if len(survived):
                intervals = measures(survived, survived, arm)
                witness[:, 0] = np.minimum(witness[:, 0], intervals[:, 0])
                witness[:, 1] = np.maximum(witness[:, 1], intervals[:, 1])
            keep.append(children[lower <= 1.e-7])
        cells = np.vstack(keep)
        if not len(cells):
            raise ValueError('incompatible nominal clock')
        if verbose:
            print(arm, level, len(cells), np.round(measures(np.maximum(0, cells-h), cells+h, arm)[0], 5), flush=True)
        if len(cells)>250000:
            raise RuntimeError('refine only the boundary before going deeper')
    intervals = measures(np.maximum(0, cells-h), cells+h, arm)
    labels = ['total', 'opening' if arm == 0 else 'ends', 'gap1', 'gap2', 'internal']
    if arm == 0:
        labels += ['closing', 'after_first']
    labels = ['total']+[v for key in labels[1:] for v in (key, key+'_fraction')]
    return dict(depth=depth, cells=len(cells), outer=dict(zip(labels, intervals.tolist(), strict=True)),
                witnesses=dict(zip(labels, witness.tolist(), strict=True)))
