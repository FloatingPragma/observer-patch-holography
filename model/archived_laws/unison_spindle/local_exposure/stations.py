"""Two electric instruments, a force reader and a separate hand experiment."""

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock, clock_trial
from ..paired_signals import choice

DESIGNS = {'4-16': (4, 16), '2-8': (2, 8)}
ORDERS = ('first', 'last', 'equal')


def intervals(short, long, order):
    """Pairs of closes, starting with the longer interval. Leave one report unused."""
    if order == 'first':
        return (short+1, short+1+long), (0, short)
    if order == 'last':
        return (0, long), (long+1, long+1+short)
    if order == 'equal' and (long+short) % 2 == 0:
        k = (long+short)//2
        return (k+1, 2*k+1), (0, k)
    raise ValueError('unknown ordering or uneven split')


def stations(faces):
    """A greedy set with disjoint corner meters."""
    blocked = set()
    homes = []
    for home, corners in enumerate(faces):
        if len(set(corners)) != 3:
            raise ValueError('invalid station')
        if blocked.isdisjoint(corners):
            homes.append(home)
            blocked.update(corners)
    return np.array(homes)


def layout(info, chosen):
    d = balance.design(info)[0]
    loops = balance.loops(info, d)
    edges = np.array([np.flatnonzero(d[i]) for i in chosen])
    if edges.shape != (len(chosen), 3) or np.unique(edges).size != edges.size:
        raise ValueError('reused contact')
    c = (2*loops/np.abs(loops).sum(axis=0))[edges]
    corners = [np.flatnonzero(np.any(m != 0, axis=0)) for m in c]
    if (any(set(info['faces'][i]) != set(t) for i, t in zip(chosen, corners, strict=True))
            or len(set(np.concatenate(corners))) != 3*len(chosen)):
        raise ValueError('reused or absent corner')
    return edges, c


def boundary(transfer, opened, closed, forces, a, b):
    """Form impulses at the four electric readings and the interval mean force.

    The inputs are already restricted to each station's three contacts.
    """
    if not 0 <= a < b < len(opened)-1:
        raise ValueError('missing boundary repeat')
    total = transfer[a+1:b+1].sum(axis=0)
    x = total + opened[a+1] - opened[b+1]
    z = total + closed[a] - closed[b]
    return np.stack((x, z, forces[a+1:b+1].mean(axis=0)), axis=1)


def measurements(info, tape, chosen):
    """Use only the delivered chart, local transfers and meter channels."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    edges, c = layout(info, chosen)
    covariance = (39/25)*c@c.transpose(0, 2, 1)
    # Only the first 23 active reports can enter the longest comparison.
    transfer = choice.gains(grid, words)[:23, edges]
    opened = (tape['lo'][:23, edges]+tape['hi'][:23, edges])/2
    closed = tape['close'][:23, edges]
    rim = tape['rate'][:23, :, 1::2]@np.array([.4, -.6])
    forces = np.einsum('hec,tc->the', c, rim)
    pairs = {}
    for design, (s, l) in DESIGNS.items():
        if len(opened) < s+l+3:
            continue
        for order in ORDERS:
            legs = intervals(s, l, order)
            pairs[design, order] = np.stack([
                boundary(transfer, opened, closed, forces, a, b) for a, b in legs
            ], axis=1)
    return covariance, pairs


def angular(info, contrast, signs, chosen):
    """Calculate phase coefficients with all signs hidden, then attach the answers."""
    stop = min(info['passes'], 22)
    mask = signs[0, :stop] != 0
    view = dict(info, passes=stop)
    d = clock.design(view, contrast[:stop], mask.astype(int))
    origin, tags = clock_trial.routes(view, reader.layout(view), d, mask)
    take = np.isin(origin, chosen)
    hands = d[take].copy()
    hands['plus'] = False
    answers = signs[:, hands['write']-1, hands['receiver']].T
    if not np.isin(answers, [-1, 1]).all():
        raise ValueError('missing hand sign')
    return hands, tags[take, 2] > 0, answers
