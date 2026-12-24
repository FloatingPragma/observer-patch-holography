"""Active triplet timing on exchanged hands, allowing an arbitrary doublet phase."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial as trial, trial_booking as booking
from ..paired_signals import read
from . import shared, terminal


def paths(info, tape, h):
    n = min(len(h), clock.STOP)
    contrast = tape['lo'][:n]-tape['hi'][:n]
    mask = h[:n] != 0
    data = clock.design(info, contrast, mask.astype(int))
    other = clock.design(info, contrast, mask.astype(int), native=True)
    _, tags = trial.routes(info, reader.layout(info), data, mask)
    for k in ('write', 'receiver', 'age', 'stay'):
        np.testing.assert_array_equal(data[k], other[k])
    # The l1 coefficient distance bounds the amplitude difference for any phases.
    envelope = (abs(data['poly']-other['poly']).sum(axis=1)
                +abs(data['high']-other['high']))
    take = (~data['stay']) & (data['write'] <= shared.WIDTH)
    return data[take], tags[take, 1], envelope[take]


def groups(data, charge, full):
    end = data['write']
    start = end-data['age']
    masks = dict(all=np.ones(len(data), bool), first=end == 1, charged=charge != 0,
                 other=charge == 0, vacancy=charge == -1, double=charge == 1)
    if full:
        masks.update(early=end <= 24, late=start >= 24,
                     early_charged=(end <= 24) & (charge != 0),
                     late_charged=(start >= 24) & (charge != 0))
    return masks


def collect(root):
    anchor = json.loads((read.HERE/'native.json').read_bytes())
    books = {}
    for arm in ('spindle', 'loom'):
        path = root/arm/'manifest.json'
        if booking.digest(path) != anchor[arm]:
            raise ValueError('unknown active archive')
        books[arm] = json.loads(path.read_bytes())
    totals = defaultdict(lambda:np.zeros(len(terminal.EPS)))
    scans = defaultdict(lambda:np.zeros(terminal.N))
    controls = defaultdict(float)
    counts, worst = {}, 0.
    for key, entry in books['spindle'].items():
        if isinstance(anchor['cases'][key], dict):
            continue
        paired = books['loom'][key]
        for name in ('home.json', 'pass.npz'):
            if entry['files'][name] != paired['files'][name]:
                raise ValueError('different matched preparations')
        info, tape, h = trial.read(root/'spindle', key, entry)
        _, _, loom = trial.read(root/'loom', key, paired)
        np.testing.assert_array_equal(h != 0, loom != 0)
        data, charge, error = paths(info, tape, h)
        masks = groups(data, charge, len(h) >= shared.WIDTH)
        counts[key] = [int(m.sum()) for m in masks.values()]
        worst = max(worst, float(error.max(initial=0.)))
        for start in range(0, len(data), 256):
            s = slice(start, start+256)
            block = data[s]
            take = block['write']-1, block['receiver']
            block['plus'] = h[take] > 0
            test, grid = shared.scores(block, True, error[s, None])
            block['plus'] = loom[take] > 0
            control, _ = shared.scores(block, False, error[s, None])
            for name, mask in masks.items():
                ids = mask[s]
                totals[name] += test[ids].sum(axis=0)
                scans[name] += grid[ids].sum(axis=0)
                controls[name] += float(control[ids, 0].sum())
    result = {}
    for j, name in enumerate(totals):
        sizes = [row[j] for row in counts.values() if j < len(row)]
        result[name] = dict(signs=sum(sizes), settlements=len(sizes), loom=controls[name],
                            **terminal.regions(totals[name], scans[name]))
    return dict(counts=counts, max_amplitude_padding=worst, result=result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(collect(parser.parse_args().root), indent=2, allow_nan=False))
