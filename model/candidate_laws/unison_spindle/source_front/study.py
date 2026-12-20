"""Check both deliveries and reveal the two independently noisy outcomes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import connection, reader
from .. import trial_booking as booking
from ..surface_memory import mirror, returns
from . import distance, forecast, panel, shape, timing


def verify(initial, other, ids):
    left = initial['lo']-initial['hi']
    right = other['lo']-other['hi']
    left[0, ids] *= -1
    np.testing.assert_array_equal(left > 0, right > 0)
    error = float(abs(left-right).max())
    if not error <= 1.e-10:
        raise ArithmeticError('comparison difference changed elsewhere')
    for col in ('rate', 'close'):
        if np.array_equal(initial[col], other[col]):
            raise ValueError('reused answers')
    return error


def released(info):
    return {k: info[k] for k in ('level', 'faces', 'neighbors', 'ballots',
                                  'partners', 'initial_loads')}


def inspect(root, key, pins):
    (info, tape, *_), _ = panel.read(root/key/'ordinary', key, pins['ordinary'])
    result = dict(reports=info['passes'], contacts=0)
    if not info['passes']:
        return result
    chart = released(info)
    grid = reader.layout(chart)
    geometry = returns.chart(chart)
    mesh = connection.Mesh(chart)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    opening = tape['lo'][0]-tape['hi'][0]
    trial = forecast.prepare(chart, grid, geometry, mesh, words[:, 0], opening)
    if trial is None:
        if 'reverse' in pins:
            raise ValueError('unexpected second launch')
        return result
    result.update(contacts=len(trial.ids), first=int(trial.ids[0]))
    (second, changed, *_), _ = panel.read(root/key/'reverse', key, pins['reverse'])
    if second != info:
        raise ValueError('different repair or settlement')
    error = verify(tape, changed, trial.ids)
    positive = bool(opening[trial.ids[0]] > 0)
    np.testing.assert_array_equal(trial.contrasts[int(positive)], opening)
    np.testing.assert_array_equal(trial.contrasts[int(not positive)], changed['lo'][0]-changed['hi'][0])
    n = min(forecast.LAGS, info['passes']-1)
    if not n:
        return result
    # The second analysis separately discloses all later transfers.
    drive = mirror.gains(grid, words[:, :n])
    full, discrepancy = forecast.predict(grid, mesh, trial.contrasts, drive, trial.distance)
    checks = dict(contrast=error, forecasts=max(discrepancy, trial.check),
                  magnitude=forecast.magnitude_error(trial, full))
    # For rank tests use only the two independent meter streams, with
    # the original orientation placed first when the bit is positive.
    original = dict(ring=tape['rate'][1:n+1], electric=tape['close'][:n, :, None])
    reversal = dict(ring=changed['rate'][1:n+1], electric=changed['close'][:n, :, None])
    answers = dict(original)
    answers['electric'] = (original['electric']+(tape['lo'][1:n+1]+tape['hi'][1:n+1])[:, :, None]/2)/2
    tests, local, cuts = {}, {}, {}
    for kind in forecast.CHANNELS:
        diff = (1 if positive else -1)*(original[kind]-reversal[kind])
        tests.update(shape.tests(kind, trial, full, answers[kind], diff, positive))
        local.update(distance.tests(kind, trial, full, diff))
        cuts.update(timing.measure(kind, trial, full, diff))
    result.update(positive=positive, checks=checks, tests=tests, local=local, cuts=cuts)
    return result


def job(args):
    root, key, pins = args
    return key, inspect(root, key, pins)


def collect(root, workers, table=None):
    path = root/'panel.json'
    book = json.loads(path.read_bytes())
    if list(book) != panel.KEYS:
        raise ValueError('different sequence')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        cases = dict(pool.map(job, [(root, key, pins) for key, pins in book.items()]))
    def family(field):
        labels = next(row[field] for row in cases.values() if field in row)
        missed = {name: dict(success=False, missing=True, tie=False) for name in labels}
        return [row.get(field, missed) for row in cases.values()]

    original, local = family('tests'), family('local')
    records = [a | b for a, b in zip(original, local, strict=True)]
    order = list(records[0])
    if table is not None:
        with table.open('w', encoding='utf8', newline='') as stream:
            out = csv.writer(stream, lineterminator='\n')
            out.writerow(['key', 'reports', 'contacts', 'first', 'positive', *order])
            for (key, case), record in zip(cases.items(), records, strict=True):
                out.writerow([key, case['reports'], case['contacts'], case.get('first'),
                              case.get('positive'), *[cell(record[k]) for k in order]])
    return dict(kernel=panel.KERNEL, panel_sha256=booking.digest(path), starts=len(cases),
                first=panel.KEYS[0], last=panel.KEYS[-1], risk=shape.RISK,
                selected=sum(row['contacts'] for row in cases.values()),
                omitted=[k for k, row in cases.items() if 'tests' not in row],
                short=[k for k, row in cases.items() if row['reports'] <= forecast.LAGS],
                maxima={k: max(row['checks'][k] for row in cases.values() if 'checks' in row)
                        for k in ('contrast', 'forecasts', 'magnitude')},
                tests=shape.summarize(original), distance_risk=distance.RISK,
                local=distance.summarize(local),
                timing=timing.summarize([case.get('cuts', {}) for case in cases.values()]))


def cell(record):
    if record.get('missing'):
        return 'missing'
    if record['tie']:
        return 'tie+' if record['success'] else 'tie-'
    return '+' if record['success'] else '-'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--table', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = collect(args.root, args.workers, args.table)
    body = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.out:
        args.out.write_bytes(body.encode())
    else:
        print(body, end='')
