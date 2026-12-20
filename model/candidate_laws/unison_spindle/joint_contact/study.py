"""Audit fresh Collider deliveries and bound joint opening turns."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...unison import observer
from .. import trial_booking as booking
from . import audit, bounds, local, panel, response, window


def read(folder, entry, level):
    if {f: booking.digest(folder/f) for f in booking.FILES} != entry['files']:
        raise ValueError('different record files')
    log = json.loads((folder/'home.json').read_bytes())
    with np.load(folder/'pass.npz') as f, np.load(folder/'versions.npz') as g:
        tape, book = dict(f), dict(g)
    n = 20*4**level
    first, last = [observer.delivered(log, tape, book, home, corner_bundle=True)
                   for home in (0, n-1)]
    info, fields, signs, receipt = first
    if ([receipt, last[3]] != entry['receipts'] or receipt['active_sha256'] != last[3]['active_sha256']
            or info != last[0] or 'seed' in info or info['level'] != level
            or info['passes'] != entry['writes'] or set(info['final_loads']) >= {0, 2}
            or len(info['faces']) != n or not np.array_equal(signs, last[2])):
        raise ValueError('unmatched receivers')
    for key in fields:
        np.testing.assert_array_equal(fields[key], last[1][key])
    return info, fields, signs, log['seed']


def one(job):
    root, key = job
    folder = root/key
    level, seed = map(int, key[1:].split('-'))
    raw = (folder/'manifest.json').read_bytes()
    manifest = json.loads(raw)
    if list(manifest) != list(panel.ARMS):
        raise ValueError('different experiment')
    arms = []
    for arm in panel.ARMS:
        info, tape, answers, actual = read(folder/arm/'records'/key, manifest[arm], level)
        if actual != seed:
            raise ValueError('different preparation')
        for file in ('home.json', 'pass.npz'):
            if manifest[arm]['files'][file] != manifest['joint']['files'][file]:
                raise ValueError('different preparations or field records')
        arms.append(answers)
    signs = np.stack(arms)
    data = response.collect(info, tape, signs)
    total, err = audit.verify(info, tape, signs, data, seed)
    contrasts = tape['lo'][:48]-tape['hi'][:48]
    return data, dict(key=key, writes=info['passes'], signs=total, one=len(data),
                      openings=len(contrasts)*len(info['faces']),
                      port_bound=int(np.ceil(np.max(abs(contrasts))/3)),
                      discrepancy=err, manifest=sha256(raw).hexdigest())


def ambiguity(entries):
    """A fixed-ratio split imitates all signs, including those after long waits."""
    m = sum(e['openings'] for e in entries)
    z = max(e['port_bound'] for e in entries)
    numerator = m*(11*z+528)
    previous, n = 0, 1
    while 84*n <= 1000*numerator:
        previous, n = n, previous+n
    return dict(openings=m, port_bound=z, extra_turns=n,
                tv_numerator=numerator, tv_denominator=84*n)


def gather(root, level, workers):
    jobs = [(root, key) for key in panel.KEYS[level]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        blocks, entries = zip(*pool.map(one, jobs), strict=True)
    data = np.concatenate(blocks)
    digest = sha256(b''.join(bytes.fromhex(r['manifest']) for r in entries))
    bookings = np.repeat(np.arange(len(entries)), [e['one'] for e in entries])
    return data, bookings, dict(receivers=[0, 20*4**level-1], runs=len(entries),
                      writes=sum(e['writes'] for e in entries),
                      signs=sum(e['signs'] for e in entries),
                      discrepancy=max(e['discrepancy'] for e in entries),
                      split_alternative=ambiguity(entries),
                      manifests_sha256=digest.hexdigest())


def compare(data):
    results = local.measure(data)
    audit.check_scores(data, results)
    return dict(**bounds.measure(data), independent=results)


def measure(root, workers):
    result = dict(kernel=panel.KERNEL, calibration_sha256=booking.digest(bounds.LEARNED),
                  arms=panel.ARMS, risk=bounds.RISK, one_sided=float(bounds.LIMIT),
                  two_sided=float(bounds.TWO), levels={})
    for level in panel.KEYS:
        data, bookings, stats = gather(root, level, workers)
        stats['all'] = compare(data)
        if level == 2:
            charged = ((data['before'] == data['after']) & (data['after'] != 1)
                       & (data['start'] != data['end']))
            stats['moving'] = compare(data[charged])
            stats['all']['window'] = window.measure(data, bookings)
            stats['moving']['window'] = window.measure(data[charged], bookings[charged])
        result['levels'][level] = stats
        print('checked level', level, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = measure(args.root, args.workers)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
