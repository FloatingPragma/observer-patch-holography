"""Check both deliveries and bound angular change during the crossed responses."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import clock_trial, trial_booking as booking
from ..contact_echo import crossed, intervals
from . import bounds, check, order, panel

STREAMS = dict(spindle=638000, loom=637000, stopped=639000)


def match(base):
    """The other 15 settings establish which input changes at each end."""
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    if ref['kernel'] != panel.KERNEL:
        raise ValueError('kernel mismatch')
    words = {}
    for pattern in crossed.PATTERNS:
        for arm in crossed.ARMS:
            digest = booking.digest(base/pattern/arm/'manifest.json')
            if digest != ref['manifests'][pattern][arm]:
                raise ValueError('wrong control')
        words[pattern], _, info, tape = crossed.read(base, pattern)
        crossed.check_inputs(pattern, words[pattern])
        if pattern == crossed.ORIGINAL:
            original = info, tape
    crossed.check_first(words)
    return original


def read(job):
    path, files = job
    manifest = path/'manifest.json'
    item = json.loads(manifest.read_bytes())[crossed.KEY]
    for name in ('home.json', 'pass.npz'):
        if item['files'][name] != files[name]:
            raise ValueError('non-hand readings differ')
    _, _, signs = clock_trial.read(path, crossed.KEY, item)
    return booking.digest(manifest), signs[:order.terminal.WIDTH]


def collect(root, indices, arms, workers, design):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    paths = [(i, arm) for i in indices for arm in arms]
    jobs = [(root/f'hand-{i}'/arm, ref['original']['spindle']) for i, arm in paths]
    digest = sha256()
    rows = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for (i, arm), (receipt, signs) in zip(paths, pool.map(read, jobs), strict=True):
            digest.update(bytes.fromhex(receipt))
            np.testing.assert_array_equal(signs != 0, design.mask)
            actual = signs[design.mask] > 0
            j = ('stopped', *order.ARMS).index(arm)
            # Check input custody after extracting the delivered answers.
            draws = np.random.default_rng([4286093, STREAMS[arm]+i]).random(len(actual))
            np.testing.assert_array_equal(draws < design.probability[:, j], actual)
            np.testing.assert_array_equal(actual, signs[design.data['write']-1,
                                                       design.data['receiver']] > 0)
            rows[i, arm] = actual
    return rows, digest.hexdigest()


def summarize(rows, design, chains, arm, indices):
    reference = 'spindle' if arm == 'stopped' else arm
    j = order.ARMS.index(reference)+1
    counts = np.sum([rows[i, arm] for i in indices], axis=0)
    result = {}
    for name, row in chains.items():
        ids = row[reference]['ids']
        result[name] = bounds.assess(counts[ids], len(indices), design.probability[ids, j],
                                     design.probability[ids, 0])
    return result


def measure(base, earlier, fresh, workers, table):
    info, tape = match(base)
    design = order.prepare(info, tape)
    chains = order.choose(design)
    check.verify(info, design, chains)
    previous = range(intervals.N)
    old, first = collect(earlier, previous, order.ARMS, workers, design)
    prior = json.loads((crossed.HERE/'intervals.json').read_bytes())
    if prior['manifests_sha256'] != first:
        raise ValueError('different earlier hands')
    new, second = collect(fresh, panel.FRESH, order.ARMS, workers, design)
    control, third = collect(fresh, panel.CONTROL, ['stopped'], workers, design)
    rows = old | new | control
    selected = sorted({i for c in chains.values() for arm in order.ARMS for i in c[arm]['ids']})
    signs = {i: dict(events=design.labels(i), probabilities=design.probability[i].tolist())
             for i in selected}
    if table is not None:
        with table.open('w', encoding='utf8', newline='') as stream:
            out = csv.writer(stream, lineterminator='\n')
            out.writerow(['index', 'arm', *selected])
            for (i, arm), answers in rows.items():
                out.writerow([i, arm, *answers[selected].astype(int)])
    samples = {}
    for name, indices in [('archive', previous), ('fresh', panel.FRESH),
                          ('combined', range(panel.FRESH.stop))]:
        for arm in order.ARMS:
            samples[name+'_'+arm] = summarize(rows, design, chains, arm, indices)
    samples['stopped'] = summarize(rows, design, chains, 'stopped', panel.CONTROL)
    return dict(kernel=panel.KERNEL, preparation=crossed.KEY, pattern=crossed.ORIGINAL,
                receivers=[0, 319], risk=bounds.RISK, discrepancy=design.discrepancy,
                manifests=dict(archive=first, fresh=second, stopped=third),
                signs=signs, chains=chains, samples=samples)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base', type=Path)
    parser.add_argument('earlier', type=Path)
    parser.add_argument('fresh', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--table', type=Path)
    args = parser.parse_args()
    result = measure(args.base, args.earlier, args.fresh, args.workers, args.table)
    body = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.out:
        args.out.write_bytes(body.encode())
    else:
        print(body, end='')
