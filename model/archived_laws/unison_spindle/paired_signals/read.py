"""Audit both deliveries. Compare response centroids without fixing the amplitude."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import binom

from .. import clock_trial as trial, law, trial_booking as booking
from . import choice

HERE = Path(__file__).parent
PINS = (HERE.parent/'return_clock'/'manifest.json',
        HERE.parent/'return_clock'/'repeat_manifest.json',
        HERE.parent/'joint_port'/'manifest.json')
LAGS = np.arange(1, choice.LENGTH+1)
Z = -ndtri(.0005)


def fieller(trace, variance):
    """Invert the normal pivot including both tails if the area can vanish."""
    labels = np.arange(1, len(trace)+1)
    middle = labels.mean()
    lag = labels-middle
    mass, moment = trace.sum(), trace@lag
    a = mass**2-Z**2*variance*len(trace)
    b = -2*moment*mass
    c = moment**2-Z**2*variance*(lag@lag)
    if a == 0:
        if b == 0:
            return [[None, None]]
        x = float(middle-c/b)
        return [[None, x]] if b > 0 else [[x, None]]
    disc = b*b-4*a*c
    if disc < 0:
        return [[None, None]]
    x = -.5*(b+np.copysign(np.sqrt(disc), b))
    if x == 0:
        return [[None, None]]
    lo, hi = sorted((float(middle+x/a), float(middle+c/x)))
    return [[lo, hi]] if a > 0 else [[None, lo], [hi, None]]


def summarize(sample, band, j):
    data = [v[-1][j][band] for v in sample]
    loops = sum(n for n, _ in data)
    readings = np.stack([traces for _, traces in data])
    trace, control = readings.sum(axis=0)
    hits = int((readings[:, 0].sum(axis=1) > 0).sum())
    sigma = np.sqrt(3*loops*len(trace))
    result = dict(loops=loops, hits=hits, tail=float(binom.sf(hits-1, len(data), .5)),
                  z=float(trace.sum()/sigma), side_z=float(control.sum()/sigma),
                  trace=trace.tolist(), side=control.tolist(), centroid=fieller(trace, 3*loops))
    if len(trace) == choice.LONG:
        late = readings[:, :, choice.LENGTH:].sum(axis=2)
        sd = np.sqrt(3*loops*(choice.LONG-choice.LENGTH))
        recovered = int((late[:, 0] > 0).sum())
        result['extra'] = dict(hits=recovered, tail=float(binom.sf(recovered-1, len(data), .5)),
                               z=float(late[:, 0].sum()/sd), side_z=float(late[:, 1].sum()/sd))
    return result


def change(groups):
    """Late far minus near, minus early far minus near. Outer interval."""
    low, high = 0., 0.
    for sign, g in zip((1, -1, -1, 1), groups, strict=True):
        retained = g['centroid']
        if len(retained) != 1 or None in retained[0]:
            return [None, None]
        lo, hi = retained[0]
        low += lo if sign > 0 else -hi
        high += hi if sign > 0 else -lo
    return [low, high]


def audit_fields(root, key, tape):
    """Verify on the reference instrument. Never use a seed in a forecast."""
    log = json.loads((root/'records'/key/'home.json').read_bytes())
    original, raw, _ = law.settle(2, log['seed'])
    if log != original or key != f"L2-{log['seed']}":
        raise ValueError('different native repair history')
    for col in raw:
        np.testing.assert_array_equal(raw[col], tape[col], strict=True)


def report(roots, *, extended=False):
    cases, sample = {}, []
    for pin, root in zip(PINS, roots, strict=True):
        book = (root/'manifest.json').read_bytes()
        if book != pin.read_bytes():
            raise ValueError('different records')
        for key, row in json.loads(book).items():
            info, tape, _ = trial.read(root, key, row)
            status, records = choice.measure(info, tape, extended=extended)
            cases[key] = status
            if records is not None:
                audit_fields(root, key, tape)
                e, homes, matches = records
                sample.append(records)
                cases[key] = dict(edge=e, homes=homes, launches=[
                    dict(label=m['label'], sign=m['sign'],
                         sums=[float(m[g][1][0].sum()) for g in ('near', 'far')])
                    for m in matches])
    if not sample:
        raise ValueError('no pair delivered')
    groups = {epoch+'_'+band:summarize(sample, band, j)
              for j, epoch in enumerate(('first', 'repeat')) for band in ('near', 'far')}
    return dict(manifests=[booking.digest(p) for p in PINS], cases=cases, count=len(sample),
                groups=groups, change=change(groups.values()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', type=Path, nargs=3)
    parser.add_argument('--extended', action='store_true')
    args = parser.parse_args()
    print(json.dumps(report(args.roots, extended=args.extended), indent=2, allow_nan=False))
