"""Check the opening with direct block products and independent quaternion coordinates."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import ruler
from ..registration import split
from . import reports


def verify(info, tape, rows):
    data = ruler.settings(info, tape['lo'][0], tape['hi'][0])
    low = np.eye(2)+np.expm1(-1j*data['z'])[:, :, None, None]*ports.Q[data['labels'], 3:, 3:]
    product = np.eye(2)
    for k in range(6):
        product = low[:, k]@product
    scalar = np.sum(data['x']*data['n'], axis=1)
    predicted = 2*np.exp(-.5j*data['phase'])*scalar
    actual = np.trace(product, axis1=-2, axis2=-1)
    errors = [float(abs(predicted-actual).max())]
    index = {f: i for i, f in enumerate(data['faces'])}
    pick = np.array([index[f] for f in rows['corner']], int)
    raw = tape['rate'][0, rows['corner'], 2:]
    phase = data['phase'][pick]/2
    x = raw[:, 0]*np.cos(phase)-raw[:, 1]*np.sin(phase)
    y = raw[:, 0]*np.sin(phase)+raw[:, 1]*np.cos(phase)
    for name, value in [('v', 1-scalar[pick]**2), ('x', x), ('y', y)]:
        errors.append(float(np.max(abs(value-rows[name]), initial=0.)))
    words = sphere._codes(info).reshape(len(info['partners']), -1, 3)[:, 0].astype(int)
    # Check the decision at the other end, before any detector is consulted.
    for row in rows:
        a, b = int(row['home']), int(row['other'])
        code = words[b, info['partners'][b].index(a)]
        if (code//27 + code//9 % 3) % 2 != 1 or (code//3 % 3 == 1) != row['accept']:
            raise ValueError('inconsistent reciprocal gate')
    if not np.all(np.array(errors) < 1.e-10):
        raise ValueError('opening data disagree')
    return errors


def audit(job):
    name, folder, keys, pins, cache = job
    with np.load(cache/f'{name}.npz') as raw:
        data, offsets = raw['events'], np.r_[0, raw['counts'][:, 0].cumsum()]
        np.testing.assert_array_equal(raw['keys'], keys)
    errors = []
    count = 0
    for i, (_, info, tape, _, _) in enumerate(split.deliveries(folder, keys=keys, manifests=pins)):
        part = data[offsets[i]:offsets[i+1]]
        rows = part[part['label'] == 1]
        errors.append(verify(info, tape, rows))
        count += len(rows)
    return dict(starts=len(errors), questions=count, largest=np.max(errors, axis=0).tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', type=Path, nargs=4)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    jobs = [(*job, args.cache) for job in reports.sources(args.roots)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        out = dict(zip([job[0] for job in jobs], pool.map(audit, jobs), strict=True))
    body = json.dumps(out, indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
