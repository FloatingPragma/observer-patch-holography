"""Spectrum of a finite screen on four held angular bands."""
from collections import defaultdict
import json

import numpy as np

from ...unison_loom import relativity as kg
from .. import clock, clock_trial, field_transfer, growing_view, trial_booking
from . import drive, profile, spatial


def archived():
    root = clock.HERE/'clock_replica'
    manifest = root/'manifest.json'
    if trial_booking.digest(manifest) != growing_view.PINS['check']:
        raise ValueError('different clock checks')
    for key, row in json.loads(manifest.read_bytes()).items():
        info, tape, _ = clock_trial.read(root, key, row)
        yield key, info, tape


def score(inst, source, readings, gains):
    """Same drive for every hypothesis. The native direction only sets the test."""
    truth = kg.propagate(**source, k=inst['k'])
    rows = {}
    for name, gain in gains.items():
        proposal = kg.propagate(**source, k=gain)
        for ell in (1, 2, 3, 4):
            b = kg.band(ell)
            for tag, action in [(name, kg.ACTION), (name+'_classical', 0.)]:
                if not action and name != 'finite':
                    continue
                rows[tag, ell] = kg.score(truth[:, b], readings[:, b], proposal[:, b],
                                           gain[b], inst['alpha'][b], action)
    return rows


def summary(values):
    result = kg.summary(values)
    return {k:result[k] for k in ('n', 'chi2', 'upper', 'separation', 'toward_mesh', 'two_sided')}


def group(records, ldc, stop=None):
    drive.verify(ldc)
    total = defaultdict(lambda:np.zeros(6))
    counts, estimates = {}, {}
    error = check = 0.
    fits = {tag:profile.Profile() for tag in ('together', 'fixed')} if stop == kg.WINDOW else {}
    for key, info, tape in records:
        if info['level'] != 2 or key in counts:
            raise ValueError('different or repeated sphere')
        inst = kg.instrument(info)
        contrast = tape['lo'][0]-tape['hi'][0]
        d, diff = drive.source(ldc, info, contrast, inst, stop)
        check = max(check, diff)
        mesh = kg.layout(info)
        ref = kg.source(mesh, np.sqrt(kg.S)*contrast/2, kg.current(info, mesh), inst)
        error = max(error, float(abs(ref['m']-d['m'][:kg.WINDOW]).max()))
        if error > 1.e-6:
            raise ArithmeticError('unstable short source replay')
        gains = spatial.gains(2, inst)
        if not estimates:
            estimates = {name:spatial.intercept(k) for name, k in gains.items()}
        y = field_transfer.projected(tape, inst)
        t = info['passes'] if stop is None else min(info['passes'], stop)
        if len(y) != 3*info['passes']:
            raise ValueError('missing reports')
        counts[key] = t
        data = dict(x0=d['x0'], j=d['j'][:t], m=d['m'][:t])
        for tag, fit in fits.items():
            fit.add(data, y[:3*t], inst, tag == 'fixed', gains['finite'])
        for name, row in score(inst, data, y[:3*t], gains).items():
            total[name] += row
    if not counts:
        raise ValueError('empty group')
    rows = {name:[summary(total[name, i]) for i in (1, 2, 3, 4)]
            for name in sorted({k for k, _ in total})}
    reject = [i for i, row in enumerate(rows['finite'], 1)
              if min(row['two_sided'], row['upper']) < .01/8]
    scans = {tag:fit.report(gains['finite'], estimates['round']['intercept'])
             for tag, fit in fits.items()}
    return dict(reports=sum(counts.values()), spheres=len(counts), numerical=check,
                early_error=error, two_band=estimates, rejected=reject, tests=rows, scans=scans)
