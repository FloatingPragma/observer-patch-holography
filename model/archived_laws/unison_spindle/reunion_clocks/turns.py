"""Calibrate terminal rotation on immediate moves. Measure one quiet turn separately."""
from collections import defaultdict

import numpy as np

from .. import clock
from ..registration import crossing, fresh, intervals

LIMIT = np.log(4/.001)
# Terms 1, s, r, r*s, h with r the quiet triplet and h the total doublet.
FREQ = np.array([[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [0, 0, 1]])


def probability(terms, point):
    return abs(terms@np.exp(-1j*(FREQ@point)))**2


def minorant(terms, bits, centre):
    """Expand the lower bound on log likelihood ratios over the three circles."""
    ref = np.clip(probability(terms, centre), 1.e-12, 1-1.e-12)
    v = np.where(bits, ref, 1-ref)
    freq = (FREQ[:, None, :]-FREQ[None, :, :]).reshape(-1, 3)
    z = (terms[:, :, None]*terms[:, None, :].conj()).reshape(len(terms), -1)
    z[:, 0] -= ref
    linear = (np.where(bits, -1., 1.)/v)@z
    penalty = z.T@(z*crossing.weight(v)[:, None])
    total = defaultdict(complex)
    for f, a, row in zip(freq, linear, penalty, strict=True):
        total[tuple(f)] += a
        for g, b in zip(freq+f, row, strict=True):
            total[tuple(g)] += b
    return np.array(list(total)), np.array(list(total.values()))


def measure(data, terms, angles, j):
    instant = data['age'] == 1
    held = (data['age'] == 2) & (data['coverage'][:, 0] > 0)
    if not instant.any() or not held.any() or len(terms) != held.sum():
        raise ValueError('incomplete immediate or waiting observations')
    d = np.zeros(instant.sum(), dtype=clock.DTYPE)
    d['age'] = 1
    d['poly'][:, :2], d['high'] = data['terms'][instant, :2], data['terms'][instant, 2]
    bits = data['bits'][:, j]
    movement = intervals.spectral_cover(d, bits[instant], angles, limit=LIMIT)
    centre = np.array([angles[0], angles[0], 2*angles[1]])
    freq, coef = minorant(terms, bits[held], centre)
    one = crossing.cover(freq, coef, centre, depth=7, limit=LIMIT)
    low, last, total = one['angles']
    source, terminal = movement['cover']
    high = [total[0]-terminal[1], total[1]-terminal[0]]
    return dict(immediate=movement, held=int(held.sum()), regions=one,
                terminal_overlap=max(source[0], last[0]) <= min(source[1], last[1]),
                quiet=[low, high], quiet_over_moving=intervals.rate_ratio(movement['cover'],
                                                                         [low, high]))


def estimate(data, terms, angles):
    return {law:measure(data, terms, angles[j], j) for j, law in enumerate(fresh.ARMS)}
