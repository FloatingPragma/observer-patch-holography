"""Read the preselected station trials. Pool only within a construction."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from .. import clock_trial as trial, trial_booking as booking
from . import angles, apparatus, audit, predict, routes


def compare(trips, readings, spindle):
    count, tests, blocks = Counter(), [], []
    for r in trips:
        if not r.start:
            count['initial'] += 1
        elif not any(s.read for s in r.steps[:-1]):
            count['no_intermediate'] += 1
        elif r.tied:
            count['tied'] += 1
        else:
            count['admitted'] += 1
            if r.returned:
                count['returned'] += 1
    for n in sorted({len(r.steps) for r in trips}):
        rows = [r for r in trips if len(r.steps) == n and r.start and not r.tied
                and any(s.read for s in r.steps[:-1])]
        if not rows:
            continue
        forecasts = predict.forecasts(rows, spindle)
        active = np.array([all(s.crossings for s in r.steps) for r in rows])
        if n <= angles.MAX_MOVES and active.any():
            coeff = angles.spectrum([r for r, keep in zip(rows, active, strict=True) if keep])
            check = angles.probabilities(coeff, *predict.reference(spindle))[0][:, 0]
            np.testing.assert_allclose(check, forecasts['reference'][active], rtol=0., atol=1.e-10)
        signs = np.array([readings[r.end-1, r.steps[-1].home] for r in rows])
        if not np.all(abs(signs) == 1):
            raise ValueError('missing station sign')
        if n <= angles.MAX_MOVES and active.any():
            blocks.append((coeff, np.full(active.sum(), n), signs[active] > 0))
        scores = predict.scores(forecasts, signs > 0)
        for i, r in enumerate(rows):
            tests.append((r.returned, r.charge, signs[i] > 0, forecasts['reference'][i],
                          [v[i] for v in scores.values()]))
    return dict(count), tests, blocks


def upper_tail(p, observed):
    """Conditional Poisson-binomial tail with each plus probability rounded up."""
    law = np.ones(1)
    for q in np.minimum(1., p+predict.MARGIN):
        law = np.convolve(law, [1-q, q])
    return float(law[observed:].sum())


def summarize(rows):
    back, charge, plus, forecast, logs = map(np.array, zip(*rows, strict=True))
    out = {}
    for key, keep in [('all', charge != 0), ('return', back),
                      ('negative', charge < 0), ('positive', charge > 0)]:
        p = forecast[keep]
        value = dict(zip(predict.CONTROLS, logs[keep].sum(0).tolist(), strict=True))
        out[key] = dict(signs=len(p), plus=int(plus[keep].sum()), expected=float(p.sum()),
                        sd=float(np.sqrt((p*(1-p)).sum())), log_tests=value)
        out[key]['upper_tail'] = upper_tail(p, out[key]['plus'])
    return out


def report(root, spindle, fresh, verify, *, repeat=False):
    book = json.loads((root/'manifest.json').read_bytes())
    seeds = apparatus.REPEAT if repeat else apparatus.FRESH if fresh else apparatus.PILOT
    if list(book) != [f'L2-{s}' for s in seeds]:
        raise ValueError('different preparation list')
    all_tests, mobile, local, receipts = [], [], [], {}
    for key, row in book.items():
        folder = root/'records'/key
        log = json.loads((folder/'home.json').read_bytes())
        if ('instrument' in row or row['collider'] != booking.KERNEL or row['strength'] != apparatus.STRENGTH
                or row['stations'] != 'even ballots' or row['source'] != ('spindle' if spindle else 'loom')
                or key != f"L2-{log['seed']}" or log['level'] != 2 or log['strict_repairs'] != row['strict']):
            raise ValueError('different source or instrument')
        info, tape, h = trial.read(root, key, row)
        count, tests, blocks = compare(routes.plan(info, tape), h, spindle)
        with np.load(folder/'versions.npz') as saved:
            home = angles.owners(info, tape, h != 0, dict(saved), row['receipts'][0]['active_sha256'])
        receipts[key] = dict(count, owners=len(home))
        all_tests.extend(tests)
        mobile.extend(blocks)
        local.append(home)
    sample = tuple(map(np.concatenate, zip(*mobile, strict=True)))
    out = dict(manifest=booking.digest(root/'manifest.json'), receipts=receipts,
               terminal=summarize(all_tests), moving=angles.moving(*sample),
               calibrated=angles.calibrated(sample, np.concatenate(local), spindle))
    if verify:
        out['operator_error'] = max(audit.replay(root/'records'/key, spindle) for key in book)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--loom', action='store_true')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--fresh', action='store_true')
    group.add_argument('--repeat', action='store_true')
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    print(json.dumps(report(args.root, not args.loom, args.fresh, args.verify, repeat=args.repeat),
                     indent=2))
