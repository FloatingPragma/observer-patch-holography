"""Compare intervals with a separate calibration for each group of readings."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from . import blind, panel, ratio, stations

GROUPS = ('home', 'preparation', 'pair', 'all')


def project(raw, covariance, axis, swap):
    """Project the held electric change and mean force. No interval lengths."""
    if raw.ndim != 5 or raw.shape[2:] != (2, 3, 3) or min(raw.shape) < 1:
        raise ValueError('expected preparations, homes and two sets of three readings')
    if covariance.shape != raw.shape[:2]+(3, 3) or not np.isfinite(raw).all():
        raise ValueError('missing detector calibration or readings')
    selector = raw[..., int(swap), :]
    if axis == 'own':
        norms = np.linalg.norm(selector, axis=-1, keepdims=True)
        q = selector/np.where(norms > 0, norms, 1.)
        q[norms[..., 0] == 0] = [1., 0., 0.]
    else:
        common = ratio.directions(selector.reshape(-1, 2, 3), axis)
        q = common.reshape(*selector.shape[:2], 1, 3)
        q = q*np.where((q*selector).sum(-1, keepdims=True) < 0, -1., 1.)
    x = (q*raw[..., 1-int(swap), :]).sum(-1)
    y = (q*raw[..., 2, :]).sum(-1)
    w = np.einsum('phli,phij,phlj->phl', q, covariance, q)
    if not np.isfinite(w).all() or not (w > 0).all():
        raise ValueError('missing force noise bound')
    return x, y, w


def pool(x, y, w, group):
    """Preserve both means' ratio by using the same scale on both legs."""
    if x.shape != y.shape or x.shape != w.shape or x.ndim != 3 or x.shape[2] != 2:
        raise ValueError('expected paired projections')
    if group not in GROUPS:
        raise ValueError('unknown grouping')
    axes = {'home': 0, 'preparation': 1, 'pair': (), 'all': (0, 1)}[group]
    a, b, bound = [v.sum(axis=axes).reshape(-1, 2) for v in (x, y, w)]
    count = x.size//a.size
    return a/np.sqrt(6*count), b/np.sqrt(bound.max(axis=1, keepdims=True))


def read_one(job):
    root, key, expected, repeat = job
    _, info, tape, _ = panel.read(root, key, expected, repeat=repeat)
    homes = stations.stations(info['faces'])
    noise, pairs = stations.measurements(info, tape, homes)
    return dict(homes=homes.tolist(), passes=info['passes'], noise=noise, pairs=pairs)


def compare(raw, noise, axes):
    results = {}
    for axis in axes:
        for swap in (False, True):
            projected = project(raw, noise, axis, swap)
            label = axis+('-open' if swap else '-close')
            results[label] = {group: blind.Evidence(*pool(*projected, group)).read()
                              for group in GROUPS}
    return results


def run(root, workers, repeat):
    pins = panel.pins(repeat)
    jobs = [(root, key, pin, repeat) for key, pin in pins.items()]
    with ProcessPoolExecutor(workers) as executor:
        records = list(executor.map(read_one, jobs))
    homes = records[0]['homes']
    if any(record['homes'] != homes for record in records):
        raise ValueError('changed stations')
    result = dict(plan=panel.REPEAT_PLAN if repeat else panel.PLAN,
                  kernel=panel.standalone.KERNEL, receivers=[0, 319],
                  manifests=panel.digest(list(pins.values())), homes=homes,
                  passes=[record['passes'] for record in records])
    axes = ('own', 'bisector') if repeat else ('own', 'bisector', 'contact', 'fixed')
    for code, (short, long) in stations.DESIGNS.items():
        use = [r for r in records if r['passes'] >= short+long+3]
        if not use:
            raise ValueError('no eligible histories')
        noise = np.stack([r['noise'] for r in use])
        result[code] = dict(starts=len(use))
        for order in stations.ORDERS:
            raw = np.stack([r['pairs'][code, order] for r in use])
            spans = stations.intervals(short, long, order)
            if spans[0][0] > spans[1][0]:
                raw = raw[:, :, ::-1]
            result[code][order] = compare(raw.copy(), noise, axes)
    return result


def dump(result, depth=0):
    """Keep each inversion on a single line in the evidence file."""
    if depth == 4 or not isinstance(result, dict):
        return json.dumps(result, allow_nan=False)
    padding = '  '*depth
    rows = [padding+'  '+json.dumps(k)+': '+dump(v, depth+1) for k, v in result.items()]
    return '{\n'+',\n'.join(rows)+'\n'+padding+'}'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--development', action='store_true', help='reuse the first panel')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    args.out.write_text(dump(run(args.root, args.workers, not args.development))+'\n',
                        encoding='utf-8', newline='\n')
