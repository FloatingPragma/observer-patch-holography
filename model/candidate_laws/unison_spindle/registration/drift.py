"""What can two signs say when each exchange has an arbitrary common phase?"""
from itertools import product

import numpy as np

from .. import clock
from . import counterflow, fresh, paired_phase

DEPTH = 8
BOUND = np.sqrt(.5*np.log(4000.))


def design(pairs, triplet):
    """Plus probabilities are base + real(response * exp(-i phase))."""
    a, b, d, e, c = np.moveaxis(pairs['terms'], -1, 0)
    z = np.exp(-1j*triplet)
    low = a+(b+d)*z+e*z*z
    return abs(low)**2+abs(c)**2, 2*low.conj()*c


def contrasts(response, aim, angle, radius, directions=20):
    """Choose one separating line per exchange from the settings alone."""
    axis = np.pi/directions*np.arange(directions)
    dx, dy = np.cos(axis), np.sin(axis)
    x = response[:, 0]*np.exp(-1j*angle)
    y = response[:, 1]
    # The maximum projection for a single unknown phase is the modulus.
    # Rotate either coefficient to cover the whole angle bin.
    h = abs(x[:, None]*dx+y[:, None]*dy)
    pad = 2*np.sin(radius/2)*np.minimum(abs(x)[:, None]*abs(dx), abs(y)[:, None]*abs(dy))
    target = aim[:, 0, None]*dx+aim[:, 1, None]*dy
    gap = abs(target)-h-pad
    j = np.argmax(gap, axis=1)
    select = np.arange(len(j)), j
    length = np.maximum(0., gap[select])
    weights = (length*np.sign(target[select]))[:, None]*np.column_stack([dx[j], dy[j]])
    return weights, length*(h[select]+pad[select])


def scan(pairs, bits, triplet, high, depth=DEPTH):
    """All common phases are free. Only the difference is shared within a group."""
    if not len(pairs):
        return np.array([[-1, 1]])*2**(depth-1)
    base, response = design(pairs, triplet)
    aim = (response*np.exp(-1j*high*(1+pairs['idle']))).real
    radius = np.pi/2**depth
    centres = -np.pi+(1+2*np.arange(2**depth))*radius
    observed = bits-base
    scores = []
    for angle in centres:
        weights, cost = contrasts(response, aim, angle, radius)
        length = np.linalg.norm(weights)
        gain = (observed*weights).sum()-cost.sum()
        scores.append(gain/length if length > 1.e-10 else 0.)
    keep = np.array(scores) <= BOUND+1.e-6
    edges = np.flatnonzero(np.diff(np.r_[False, keep, False])).reshape(-1, 2)
    return edges-2**(depth-1)


def table(pairs, bits, triplet, high, depth=DEPTH):
    total = {}
    for i, j in product(range(2), repeat=2):
        take = (pairs['idle'][:, 0] == i) & (pairs['idle'][:, 1] == j)
        total[f'{i}{j}'] = scan(pairs[take], bits[take], triplet, high, depth)
    extra = paired_phase.difference(total['11'], total['00'], depth)
    return dict(phase={k:paired_phase.intervals(u, 0., depth) for k, u in total.items()},
                matched=paired_phase.intervals(extra, 0., depth))


def compare(pairs, signs, counts, fits):
    by_law = {}
    for j, arm in enumerate(fresh.ARMS):
        x, y = fits[arm]['angles'][:2]
        by_law[arm] = {}
        for label, low in [('fit', x), ('supplied', clock.LOW if arm == 'spindle' else 0.)]:
            results = {}
            for name, use in counterflow.groups(pairs):
                results[name] = table(pairs[use], signs[use, :, j], low, y)
            by_law[arm][label] = dict(triplet=low, aim=y, tables=results)
    return dict(pairs=counts['pairs'], depth=DEPTH, tables=by_law)


if __name__ == '__main__':
    counterflow.run(__doc__, compare)
