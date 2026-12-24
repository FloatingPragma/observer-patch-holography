"""Reopen the three local intervals after freeing all extra clock turns."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock_trial as trial, trial_booking as booking
from ..clock_drift import instruments as field, read as drift, uniformity
from . import interval, signals, support


def panel(d):
    fast = support.score(support.plan(d, support.reference(d)), d['plus'])
    return dict(count=len(d), fast=fast['log_test'], **interval.cover(d))


def report(root):
    path = root/'manifest.json'
    digest = booking.digest(path)
    if digest != booking.digest(Path(__file__).with_name('manifest.json')):
        raise ValueError('different clock archive')
    accepted, data, moments, guides = [], [], [], []
    for key, row in json.loads(path.read_bytes()).items():
        info, tape, h = trial.read(root, key, row)
        if info['passes'] < 31:
            continue
        accepted.append(key)
        data.append(signals.open_signs(info, tape, h))
        coefficient, sky = field.electric(info, tape, h != 0, spatial=True)
        moments.append(coefficient)
        guides.append(sky)
    d = np.concatenate(data)
    blocks = []
    for t, coef in zip(field.WINDOWS, np.sum(moments, axis=0), strict=True):
        sample = d[(d['label'] > t) & (d['label'] <= t+field.WIDTH)]
        blocks.append(dict(labels=[t+1, t+field.WIDTH], kick=field.field_set(coef),
                           nominal_z=float(field.residual(coef, 1/3)),
                           all=panel(sample), charged=panel(sample[sample['charge'] != 0])))
    result = dict(manifest=digest, accepted=accepted, windows=blocks,
                  spatial=uniformity.summarize(guides))
    for group in ('all', 'charged'):
        if all(r[group]['fast'] > support.LIMIT for r in blocks):
            result[group] = drift.differences([dict(angle=r[group]['nominal'], kick=r['kick'])
                                               for r in blocks])
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2))
