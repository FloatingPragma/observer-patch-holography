"""An untouched 48-report test on the reference instrument with a matched Loom run."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

from .. import clock_trial as trial, trial_booking as booking
from . import choice, read

SEEDS = tuple(range(266093, 426093, 1000))
KEYS = [f'L2-{s}' for s in SEEDS]


def moments(event):
    """Two rows per send. Keep signed sums even when a denominator is near zero."""
    rows = []
    for name in ('near', 'far'):
        trace = event[name][1][0]
        rows.append([float(trace.sum()), float(trace@np.arange(1, len(trace)+1))])
    return rows


def orientation(rows):
    (a, m), (b, n) = rows
    return a*n-b*m


def matched(rows):
    count = sum(orientation(x) > 0 for x in rows)
    return dict(positive=count, total=len(rows), tail=float(binom.sf(count-1, len(rows), .5)))


def manifest(root):
    book = json.loads((root/'manifest.json').read_bytes())
    if list(book) != KEYS:
        raise ValueError('missing or reordered preparation')
    return book


def statistics(sample):
    if not sample:
        raise ValueError('no repeat')
    groups = {epoch+'_'+band:read.summarize(sample, band, j)
              for j, epoch in enumerate(('first', 'repeat')) for band in ('near', 'far')}
    pairs = [matched([moments(events[j]) for _, _, events in sample]) for j in (0, 1)]
    return dict(count=len(sample), groups=groups, change=read.change(groups.values()), paired=pairs)


def measure(root):
    sample, cases = [], {}
    for key, entry in manifest(root).items():
        log = json.loads((root/'records'/key/'home.json').read_bytes())
        if log['level'] != 2 or key != f"L2-{log['seed']}" or entry['strict'] != log['strict_repairs']:
            raise ValueError('different native booking')
        info, tape, _ = trial.read(root, key, entry)
        status, item = choice.measure(info, tape, extended=True)
        cases[key] = status
        if item is not None:
            e, homes, events = item
            sample.append(item)
            cases[key] = dict(edge=e, homes=homes, launches=[
                dict(label=r['label'], sign=r['sign'], moments=moments(r)) for r in events])
    return dict(spindle=booking.digest(root/'manifest.json'), cases=cases, **statistics(sample))


def compare(root):
    """Verify both receivers in both arms. Never double the number of fields."""
    a, b = root/'spindle', root/'loom'
    first, other = manifest(a), manifest(b)
    summary = measure(a)
    for key in KEYS:
        for name in ('home.json', 'pass.npz'):
            if first[key]['files'][name] != other[key]['files'][name]:
                raise ValueError('different native field archive')
        trial.read(b, key, other[key])
    return dict(loom=booking.digest(b/'manifest.json'), **summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    args = parser.parse_args()
    if args.generate:
        booking.settle(args.root, args.generate, seeds=SEEDS)
    else:
        print(json.dumps(compare(args.root), indent=2, allow_nan=False))
