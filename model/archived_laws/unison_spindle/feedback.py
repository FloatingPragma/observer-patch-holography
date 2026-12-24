"""Joint probability bound for the paired field acting on the exchanged hands."""
import json
from math import sqrt

import numpy as np

from . import paired, partner, spacing, thermal
from .clock import HERE
from ..unison_loom import surface


def paths(info, b):
    """Route every hand. Each directed traversal adds the edge's central projection."""
    m = spacing.reader.layout(info)
    words = spacing.sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    left = words[m.pair[:, 0], :, m.slot[:, 0]].T
    swaps = ((left//27 != left//3 % 3) & ((left//27+left//9 % 3) % 2 == 1))
    tracks = np.zeros((len(swaps), m.n, 8))
    for edges in m.visits:
        t, col = np.where(swaps[:, edges])
        moving = edges[col]
        i, j = m.pair[moving].T
        delta = b['P'][moving]
        tracks[t, i], tracks[t, j] = tracks[t, j]-delta, tracks[t, i]+delta
    if np.max(abs(tracks.sum(axis=1))) > 1.e-10:
        raise ArithmeticError('unbalanced phases')
    return int(np.count_nonzero(swaps)), tracks


def trial(key, spec, scales=partner.public):
    info, _, _, pair = spacing.receive(HERE/'records'/key)
    if pair != spec['receipts']:
        raise ValueError('unmatched deliveries')
    b = surface.frame(info)
    count, track = paths(info, b)
    variance = {}
    for band in thermal.BANDS:
        k, alpha = float(b['k'][band][0]), float(b['alpha'][band][0])
        first, kicks = thermal.field.response(len(track), k, alpha)
        # Under the comparison with mean transport, the magnetic probe
        # sees kX+m. Undo the meter gain to obtain Var X just before this read.
        def diag(u):
            return (alpha/(thermal.field.S*k*k))*(u[1::3]**2).sum(axis=1)
        a, c = diag(first), diag(kicks)
        length2 = (track[:, :, band]**2).sum((1,2))
        for label, rate in paired.RATES.items():
            q, noise = scales(2*np.arcsin(k/6), rate)
            variance[label] = variance.get(label, 0.)+length2*(noise*a+q*q*c)
    return dict(exchanges=count, active=info['passes'],
                transport={k:float(5/12*np.sqrt(v).sum()) for k,v in variance.items()})


def report(scales=partner.public, base=None):
    if base is None:
        base = json.loads((HERE/'partner.json').read_bytes())
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    rows = {k:trial(k, r, scales) for k,r in manifest.items()}
    results = {}
    for label in paired.RATES:
        old = base['groups']['all'][label]
        cost = sum(d['transport'][label] for d in rows.values())
        results[label] = dict(before=old['tv_total'], transport=cost,
                              total=min(1., old['tv_total']+cost))
    return dict(panels=rows, exchanges=sum(d['exchanges'] for d in rows.values()), rates=results)


if __name__ == '__main__':
    data = report()
    (HERE/'feedback.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    print(data['exchanges'], data['rates'])
