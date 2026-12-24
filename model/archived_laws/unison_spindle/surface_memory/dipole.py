"""Audit whether the signed rotation and the radial test use the same modes."""

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from ..registration import split
from .reports import CUT, H, S, loops, prefix, transfers
from .forecast import predict
from .rotation import KEYS, RECEIPT

PANEL = RECEIPT.parent.parent
LIMIT = NormalDist().inv_cdf(1-.01/32)


def window(info, tape):
    n = len(tape['rate'])
    if n < CUT:
        return None, None
    data = prefix(info, tape)
    f = predict(data)
    if f is None:
        return None, None
    basis = data.basis
    if tuple(basis.sizes[:2]) != (3, 5):
        raise ValueError('unexpected dipole or quadrupole')
    periods = f.period[[0, 3]]
    p = periods[0]
    if not np.isfinite(p) or p < 8 or n < CUT+np.floor(9*p/8)+1:
        return periods, None
    spans = np.floor((np.arange(5)*2+1)*p/8).astype(int)
    # The first hidden report has lag 1. Average complete windows over (lo, hi].
    a, b = CUT+spans[:-1], CUT+spans[1:]
    paired = (tape['close'][:-1]+(tape['lo'][1:]+tape['hi'][1:])/2)/2
    width = (b-a)[:, None]
    drive = transfers(info, slice(a[0], b[-1]), basis)[:, :3]
    loop = loops(tape['rate'][a[0]:b[-1]], basis)[:, :3]
    g = np.add.reduceat(loop, a-a[0], axis=0)/width
    level_change = (paired[b-1]-paired[a-1])@basis.seams[:, :3]
    electric = (np.add.reduceat(drive, a-a[0], axis=0)-level_change)/(width*H*basis.k[:3])
    return periods, (f.held[:3], f.electric[:3], g, electric,
                     basis.noise[:3]/width, (1/S)/(width*H*basis.k[:3])**2)


def summarize(rows):
    if not rows:
        return None
    x, p, g, e, vg, ve = map(np.array, zip(*rows, strict=True))
    out = []
    for j in range(4):
        target, other = (p, x) if j % 2 == 0 else (x, p)
        power = np.sum(other**2)
        w = target-other*(np.sum(target*other)/power) if power else target
        if np.sum(w*w) <= 1.e-12:
            out.append(None)
            continue
        w = w*(1, -1, -1, 1)[j]/np.sum(w*w)
        values = []
        for y, v in [(g, vg), (e, ve)]:
            slope = np.sum(w*y[:, j])
            error = np.sqrt(np.sum(w*w*v[:, j]))
            values.append([float(slope), float(error)])
        out.append(values)
    return out


def evaluate(root, keys, pins):
    estimates = []
    rows = []
    for _, info, tape, _, _ in split.deliveries(root, keys=keys, manifests=pins):
        periods, result = window(info, tape)
        if periods is not None:
            estimates.append(periods)
        if result is not None:
            rows.append(result)
    return dict(manifests=pins, comparison_limit=LIMIT, starts=len(keys), fitted=len(estimates), complete=len(rows),
                min_period=np.min(estimates, axis=0).tolist() if estimates else None,
                max_period=np.max(estimates, axis=0).tolist() if estimates else None,
                slopes=summarize(rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel', choices=('rotation', 'local', 'reunion'))
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    if args.panel == 'rotation':
        keys, path = KEYS, RECEIPT
    elif args.panel == 'local':
        from ..registration import local_turn
        keys, path = local_turn.KEYS, PANEL/'registration/local_turn.json'
    else:
        from ..reunion_clocks import fresh
        keys, path = fresh.KEYS, PANEL/'reunion_clocks/repeat.json'
    pins = json.loads(path.read_bytes())['manifests']
    print(json.dumps(evaluate(args.root, keys, pins), allow_nan=False, indent=2))
