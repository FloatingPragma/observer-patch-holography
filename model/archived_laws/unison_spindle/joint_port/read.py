"""Check the deliveries, bound the turn and score the pulse ordering."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock, clock_trial as trial, trial_booking as booking
from ..return_clock import audit
from . import apparatus, interval, prefix, signals, support


def one(info, tape, h, *, reverse=False, budgets=None):
    frames = []
    data = signals.open_signs(info, tape, h, frames=frames)
    station = np.asarray(info['ballots']) % 2 == 0
    forecasts = prefix.responses(station, h, frames)
    joined = signals.Joint(data)
    p = signals.chance(data, joined.amplitude(clock.LOW))
    a, b, c = signals.ordered(data)
    q = signals.chance(data, a+b*np.exp(-1j*clock.LOW)+c*np.exp(-1j*clock.RHO*clock.LOW))
    predicted = forecasts[:, data['label']-1, data['end']]
    np.testing.assert_allclose(predicted, [p, q], rtol=0., atol=1.e-10)
    if reverse:
        forecasts = forecasts[::-1]
    test = prefix.score(forecasts, h, support.ERROR)
    if budgets is not None:
        test['radius'] = prefix.stability(station, h, frames, budgets, support.ERROR)
    return data, test


def panel(d):
    p = support.reference(d)
    return dict(count=len(d), sharp=int((d['eta'] == 1).sum()),
                plus=int(d['plus'].sum()), expected=float(p.sum()),
                fast=support.score(support.plan(d, p), d['plus']),
                separate=support.score(support.plan(d, p, ordered=True), d['plus']),
                angles=interval.cover(d))


def report(root, fresh, verify):
    path = root/'manifest.json'
    book = json.loads(path.read_bytes())
    seeds = apparatus.FRESH if fresh else apparatus.stations.PILOT
    if list(book) != [f'L2-{s}' for s in seeds]:
        raise ValueError('different preparations')
    records = []
    per_run = {}
    errors = []
    for key, row in book.items():
        folder = root/'records'/key
        log = json.loads((folder/'home.json').read_bytes())
        if (row['source'] != 'spindle' or row['instrument'] != 'JointPort'
                or row['collider'] != booking.KERNEL or row['stations'] != 'even ballots'
                or row['strength'] != apparatus.stations.STRENGTH or log['level'] != 2
                or key != f"L2-{log['seed']}" or row['strict'] != log['strict_repairs']):
            raise ValueError('different instrument or booking')
        observed = trial.read(root, key, row)
        budgets = [] if verify else None
        if verify:
            errors.append(audit.replay(folder, True, instrument=apparatus.JointPort,
                                       budgets=budgets))
        data, test = one(*observed, budgets=budgets)
        records.append(data)
        per_run[key] = dict(test, one=len(data), charged=int((data['charge'] != 0).sum()))
    d = np.concatenate(records)
    result = dict(manifest=booking.digest(path), rows=per_run,
                  prefix=dict(count=sum(r['count'] for r in per_run.values()),
                              log_test=sum(r['log_test'] for r in per_run.values())),
                  charged=panel(d[d['charge'] != 0]), all=panel(d))
    if verify:
        result['operator_error'] = max(errors)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--fresh', action='store_true')
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    print(json.dumps(report(args.root, args.fresh, args.verify), indent=2))
