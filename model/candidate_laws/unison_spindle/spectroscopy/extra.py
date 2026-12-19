"""An independent test of adding the two-band intercept again."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

from ...unison_loom import relativity as kg
from .. import clock_trial, trial_booking
from ..field_transfer import projected
from ..paired_signals import standalone
from ..registration import fresh
from . import drive, profile, spatial

KEYS = [f'L2-{seed}' for seed in range(570093, 594093, 1000)]
GAP = .008233834459645373
STOP = 48


def compare(k, data, y, inst, fixed):
    """Whiten the two forecasts without the measured answers in the direction."""
    shifted = 2*np.sin(.5*kg.H*np.sqrt(profile.frequency2(k)+GAP))/kg.H
    predictions = []
    for trial in [k, shifted]:
        if fixed:
            # Keep electric gain g and choose m' so the equivalent oscillator
            # has the same impulse, trial*m' = g*m.
            ratio = inst['k']/trial
            pred = kg.propagate(data['x0'], data['j'], data['m']*ratio, trial)
            pred[1::3] /= ratio
        else:
            pred = kg.propagate(**data, k=trial)
        predictions.append(pred[:, :15])
    weight = np.full_like(predictions[0], kg.S)
    weight[1::3] /= inst['alpha'][:15]
    first, second = predictions
    return np.array([first.size, np.sum(weight*(second-first)**2),
                     np.sum(weight*(y[:, :15]-first)**2), np.sum(weight*(y[:, :15]-second)**2)])


def result(totals):
    n, d2, first, second = totals
    rows = {}
    for key, loss, other in [('finite', first, second), ('added', second, first)]:
        z = (loss-other+d2)/(2*np.sqrt(d2))
        tail, upper = 2*norm.sf(abs(z)), chi2.sf(loss, n)
        rows[key] = dict(chi2=float(loss), z=float(z), upper=float(upper),
                         two_sided=float(tail), reject=bool(min(tail, upper) < .01/8))
    return dict(n=int(n), separation=float(np.sqrt(d2)), log_gain=float((second-first)/2),
                tests=rows)


def evaluate(root, ldc, pin):
    drive.verify(ldc)
    path = root/'manifest.json'
    if trial_booking.digest(path) != pin:
        raise ValueError('different repeats')
    book = json.loads(path.read_bytes())
    if list(book) != KEYS:
        raise ValueError('unexpected bookings')
    totals = {'together':np.zeros(4), 'fixed':np.zeros(4)}
    error = check = 0.
    k = spatial.proposal(2, spatial.chart())['finite']
    for key, row in book.items():
        info, tape, _ = clock_trial.read(root, key, row)
        inst = kg.instrument(info)
        contrast = tape['lo'][0]-tape['hi'][0]
        d, diff = drive.source(ldc, info, contrast, inst, STOP)
        mesh = kg.layout(info)
        other = kg.source(mesh, np.sqrt(kg.S)*contrast/2, kg.current(info, mesh), inst)
        error = max(error, float(abs(other['m']-d['m'][:kg.WINDOW]).max()))
        check = max(check, diff)
        y = projected(tape, inst)[:3*STOP]
        for tag in totals:
            totals[tag] += compare(k, d, y, inst, tag == 'fixed')
    if error > 1.e-6:
        raise ArithmeticError('different short polarization')
    return dict(manifest=pin, kernel=standalone.KERNEL, early_error=error, numerical=check,
                gap=GAP, results={tag:result(v) for tag, v in totals.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    if args.generate:
        standalone.run(args.root, args.ldc, KEYS)
        fresh.deposit(args.root, 'spindle', args.ldc, KEYS)
        pin = trial_booking.digest(args.root/'manifest.json')
    else:
        pin = json.loads(Path(__file__).with_suffix('.json').read_bytes())['manifest']
    print(json.dumps(evaluate(args.root, args.ldc, pin), indent=2, allow_nan=False))
