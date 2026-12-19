"""Reproduce the two archived comparisons and the separate follow-up."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np

from .. import clock, clock_trial, trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh as paired, local_turn, split
from ..reunion_clocks import fresh as previous, study
from . import blind, fresh, reader

HERE = Path(__file__).parent
ORIGINAL = '2e4aca55f721b4684cfa2fa7ae160d0feff015e3'


def source():
    for group in ('known', 'fresh'):
        pinned = json.loads((clock.HERE/f'clock_trial_{group}.json').read_bytes())
        sources = []
        for arm in paired.ARMS:
            root = clock_trial.ROOTS[arm]
            if group == 'fresh':
                root = root/'clock_replica'
            manifest = root/'manifest.json'
            if booking.digest(manifest) != pinned[arm]['manifest']:
                raise ValueError('different clock archive')
            sources.append((root, json.loads(manifest.read_bytes())))
        for key in pinned['spindle']['runs']:
            a, b = [clock_trial.read(root, key, book[key]) for root, book in sources]
            if a[0] != b[0]:
                raise ValueError('different histories')
            for col in a[1]:
                np.testing.assert_array_equal(a[1][col], b[1][col])
            yield key, *a, b[2]


def archives(first, second):
    for root, name, keys in [(first, 'archive', local_turn.KEYS), (second, 'repeat', previous.KEYS)]:
        stored = json.loads((study.HERE/(name+'.json')).read_bytes())
        if standalone.KERNEL != stored['kernel']:
            raise ValueError('different Collider')
        yield from split.deliveries(root, keys=keys, manifests=stored['manifests'])


def measure(mode, roots, jobs):
    result = dict(calibration=booking.digest(local_turn.LEARNED), collider=ORIGINAL)
    if mode == 'original' and not roots:
        records = source()
    elif mode == 'archive' and len(roots) == 2:
        result.update(sources=[booking.digest(study.HERE/(s+'.json')) for s in ('archive', 'repeat')],
                      kernel=standalone.KERNEL)
        records = archives(*roots)
    elif mode in ('repeat', 'blind', 'diagnostic') and len(roots) == 1:
        pins = {k:booking.digest(roots[0]/k/'manifest.json') for k in paired.ARMS}
        result.update(manifests=pins, kernel=standalone.KERNEL)
        keys = fresh.BLIND if mode == 'blind' else fresh.KEYS
        records = split.deliveries(roots[0], keys=keys, manifests=pins)
    else:
        raise ValueError('wrong number of input directories')
    file = HERE/f'{mode}.json'
    if file.exists():
        saved = json.loads(file.read_bytes())
        if any(saved[k] != v for k, v in result.items()):
            raise ValueError('unrecognized source or calibration')
    read = partial(reader.panel, unsigned_control=mode == 'blind')
    if jobs == 1:
        panels = list(map(read, records))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            panels = list(pool.map(read, records))
    if mode in ('blind', 'diagnostic'):
        result['field'] = blind.analyze(panels)
    if mode == 'blind':
        result['control'] = blind.analyze(panels, meters=('unsigned',))
    if mode == 'diagnostic':
        earlier = json.loads((HERE/'repeat.json').read_bytes())
        if any(earlier[k] != result[k] for k in ('manifests', 'kernel', 'calibration')):
            raise ValueError('different retrospective cohort')
    else:
        result.update(reader.summarize(panels))
    if mode == 'original':
        result['example'] = next(r for k, paths in panels if k == 'L2-111093'
                                 for r in paths if r['home'] == 31)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['original', 'archive', 'repeat', 'diagnostic', 'blind'])
    parser.add_argument('roots', type=Path, nargs='*')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(measure(args.mode, args.roots, args.jobs), indent=2, allow_nan=False))
