"""Repeat the fixed clock comparison on earlier standalone Spindle histories."""
import argparse
import json
from pathlib import Path

from .. import clock_trial, trial_booking
from ..paired_signals import read
from ..registration import fresh, predict, split
from ..spectroscopy import carrier, drive
from . import clock_readings, results


def earlier(native, angles, receivers):
    ident = json.loads((read.HERE/'standalone.json').read_bytes())
    path = native/'manifest.json'
    if trial_booking.digest(path) != ident['manifest']:
        raise ValueError('different standalone archive')
    book = json.loads(path.read_bytes())
    if set(book) != set(ident['cases']):
        raise ValueError('different selected starts')
    for key, row in book.items():
        yield key, *clock_trial.read(native, key, row)
    yield from split.deliveries(angles)
    pins = json.loads((predict.HERE/'receiver.json').read_bytes())['manifests']
    yield from split.deliveries(receivers, keys=fresh.RECEIVER_KEYS, manifests=pins)


def differences(item):
    """Keep every changed one percent deadline and answer under Taylor arithmetic."""
    return {name:results.table(item, name, mode='alternate') for name in results.NAMES
            if results.table(item, name, mode='alternate') != results.table(item, name)}


def compact(measured, clocks, changed):
    selected = {}
    alternate = {}
    for key, item in measured['cases'].items():
        if changes := differences(item):
            alternate[key] = changes
        selected[key] = dict(edge=item['edge'], homes=item['homes'], labels=item['labels'],
                             word=item['word'], timing={name:results.table(item, name)
                                                      for name in results.NAMES})
    if clocks.keys() != selected.keys() or changed.keys() != alternate.keys():
        raise ValueError('incomplete clock comparison')
    return dict(counts=measured['counts'], omitted=measured['omitted'],
                tests=measured['tests'], minimum=measured['minimum'],
                residual_failure=measured['residual_failure'], cases=selected,
                clocks=clock_readings.pooled(clocks), alternate=alternate,
                alternate_ratios={k:v['ratio'] for k, v in
                                  clock_readings.pooled(clocks | changed).items()})


def run(native, angles, receivers, ldc):
    drive.verify(ldc)
    clocks = {}
    changed = {}

    records = earlier(native, angles, receivers)
    measured = results.evaluate(records, ldc)
    for key, info, tape, h, *_ in earlier(native, angles, receivers):
        if key in measured['cases']:
            settings = carrier.transfers(ldc, info, tape)
            item = measured['cases'][key]
            clocks[key] = clock_readings.panel(info, tape, h, settings, item)
            if differences(item):
                changed[key] = clock_readings.panel(info, tape, h, settings, item, 'alternate')
    return compact(measured, clocks, changed)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('native', 'angles', 'receivers', 'ldc'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.native, args.angles, args.receivers, args.ldc),
                     allow_nan=False, separators=(',', ':')))
