"""Private, transfer-free electric contacts of the two arms on each report."""
from collections import Counter

import numpy as np

from ...unison_loom import balance, reader
from ..registration import terminal
from . import journeys


def sample(record, *, forecast=True):
    key, info, tape, h, alt = record
    mask = h != 0
    if not np.array_equal(mask, alt != 0):
        raise ValueError('different detector addresses')
    trips, _, owner, _ = journeys.select(info, mask)
    n = min(len(owner), len(mask)-1)
    mesh = reader.layout(info)
    d, _, f, _, _, _, o, c, z, b = balance.observations(info, tape, mask)
    if np.any(d[mesh.pair.T, np.arange(len(mesh.pair))] != np.array([[1], [-1]])):
        raise ValueError('incompatible contact addresses')
    i, j = mesh.pair.T
    shared = (owner[:n, i] != 0) & (owner[:n, j] != 0)
    active = (owner[:n, i] != 0) | (owner[:n, j] != 0)
    t, e = np.nonzero(active & ~shared & (f[:n] == 0))
    at = np.where(owner[t, i[e]], i[e], j[e])
    role = owner[t, at]
    if np.any(t == 0) or not np.all(role):
        raise ValueError('need two adjacent electric levels')
    count = Counter(returns=len(trips), turns=sum(len(a) for *_, a in trips),
                    last=int(np.count_nonzero(owner[n:])), shared=int(shared.sum()),
                    transfer=int(np.sum(active & ~shared & (f[:n] != 0))), kept=len(t))
    if 6*count['turns'] != 3*count['last']+2*count['shared']+count['transfer']+count['kept']:
        raise ValueError('lost a contact')
    # Both orientations see the same transaction. The guide uses the opening
    # differences and transactions alone. Check it by the electric update.
    # No opening of the same hand can move and avoid a reset.
    moving = mask[t, at]
    earlier = o[t, e]-o[t+1, e]
    later = c[t-1, e]-c[t, e]
    rows = dict(time=t, edge=e, address=at, role=role, moving=moving,
                opening=earlier, closing=later, force=(z[:n]@b.T)[t, e])
    if forecast:
        control = tape['lo']-tape['hi']
        probe = reader.replay(info, dict(lo=control/2, hi=-control/2), mask, stop=n)
        loops = probe['loop']
        guide = ((2*loops[:, :, 1]-3*loops[:, :, 3])/5)@b.T
        impulse = np.diff(probe['electric'], axis=0, prepend=np.zeros_like(f[:1]))
        np.testing.assert_allclose(guide, f[:n]-impulse, atol=1.e-7, rtol=0.)
        rows['guide'] = guide[t, e]
    return key, b, count, rows


def combine(cases):
    """Match the same contact across starts. Keep at least one unused label between runs."""
    keys, totals, sets = [], Counter(), []
    for key, matrix, count, rows in cases:
        if not sets:
            b = matrix
        if key in keys or not np.array_equal(b, matrix):
            raise ValueError('reused start or changed loop orientation')
        sets.append(dict(rows, time=rows['time']+len(keys)*(terminal.WIDTH+1)))
        keys.append(key)
        totals.update(count)
    data = {k:np.concatenate([r[k] for r in sets]) for k in sets[0]}
    return keys, b, totals, data
