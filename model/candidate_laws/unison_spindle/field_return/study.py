"""Evaluate the frozen forecasts, conditional response and clock comparisons."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import clock, clock_trial as trial, trial_booking as booking
from ..field_forecast import hands
from ..paired_signals import standalone
from ..registration import fresh, split
from . import compare, gain, interaction, panel, survey

RECEIPT = Path(__file__).with_suffix('.json')
COMPACT = [('age', int), ('poly', complex, (hands.LAST,)), ('high', complex)]


def intervals(placement, grid, info, tape, h, control):
    stop = survey.FULL
    mask = h[:stop] != 0
    data = clock.design(dict(info, passes=stop), tape['lo'][:stop]-tape['hi'][:stop],
                        mask.astype(int))
    data['plus'] = False
    origin, _ = trial.routes(info, grid, data, mask)
    prior = data['write']-data['age']-1
    use = (prior >= 0) & (data['age'] < hands.LAST)
    if not mask[prior[use], origin[use]].all() or np.any(data['poly'][use, hands.LAST:]):
        raise ValueError('unsupported hand path')
    sample = {}
    for key, sites in placement.stations.items():
        rows = data[use & np.isin(origin, sites)]
        short = np.empty(len(rows), COMPACT)
        short['age'], short['high'] = rows['age'], rows['high']
        short['poly'] = rows['poly'][:, :hands.LAST]
        sample[key] = (short, dict(spindle=hands.answers(rows, h),
                                   loom=hands.answers(rows, control)))
    return sample


def join(samples):
    if not samples:
        return {}
    return {k: (np.concatenate([s[k][0] for s in samples]),
                {arm: np.concatenate([s[k][1][arm] for s in samples]) for arm in fresh.ARMS})
            for k in samples[0]}


def collect(deliveries):
    placement = None
    gains = []
    events = []
    votes, paths, samples, sizes, empty = [], [], [], [], []
    for key, info, tape, h, control in deliveries:
        if info['level'] != 2 or len(h) != info['passes']:
            raise ValueError('wrong level or incomplete active history')
        if placement is None:
            placement = survey.Placement(info)
            instrument = gain.Instrument(placement, info)
        sizes.append(len(h))
        events.append(interaction.observe(info, tape))
        if len(h) <= survey.BLIND:
            continue
        forecasts = survey.first_survey(placement, info, tape)
        if forecasts is None:
            empty.append(key)
            continue
        grid, sign, plus, minus = forecasts
        votes.append(compare.votes(placement, plus, minus, tape, sign))
        if len(h) > survey.FULL:
            gains.append(instrument.read(grid, info, tape))
            nominal, changes = survey.conditional(placement, grid, info, tape)
            paths.append(compare.paths(placement, tape, nominal, changes))
            samples.append(intervals(placement, grid, info, tape, h, control))
    return placement, sizes, empty, votes, paths, join(samples), gains, events


def group(args):
    root, name, pins = args
    return collect(split.deliveries(root/name, keys=panel.GROUPS[name], manifests=pins))


def combine(parts):
    placement = parts[0][0]
    addresses = placement.addresses()
    sizes, empty, votes, paths, groups = [], [], [], [], []
    gains = []
    events = []
    for chart, lengths, missing, decisions, stats, signs, readings, marks in parts:
        if chart.addresses() != addresses:
            raise ValueError('different survey between groups')
        sizes.extend(lengths)
        empty.extend(missing)
        votes.extend(decisions)
        paths.extend(stats)
        gains.extend(readings)
        events.extend(marks)
        if signs:
            groups.append(signs)
    clocks = None
    if groups:
        observations = {k: [g[k] for g in groups] for k in placement.stations}
        clocks = hands.report(placement.stations, observations)
    return dict(addresses=addresses, reports=sizes, no_sign=empty,
                blind=len(votes), conditional=len(paths), votes=compare.tally(votes),
                paths=compare.pooled(paths), clocks=clocks, impulse=gain.report(gains),
                interaction=interaction.report(events))


def verify(result, saved):
    if isinstance(saved, dict):
        if result.keys() != saved.keys():
            raise ValueError('changed comparisons')
        for k in saved:
            verify(result[k], saved[k])
    elif isinstance(saved, list):
        for x, y in zip(result, saved, strict=True):
            verify(x, y)
    elif isinstance(saved, float):
        np.testing.assert_allclose(result, saved, rtol=1.e-8, atol=1.e-11)
    elif result != saved:
        raise ValueError('changed observation')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--register', action='store_true')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    if args.register:
        pins = {k: {arm: booking.digest(args.root/k/arm/'manifest.json') for arm in fresh.ARMS}
                for k in panel.GROUPS}
    else:
        saved = json.loads(RECEIPT.read_bytes())
        pins = saved['manifests']
    jobs = [(args.root, k, pins[k]) for k in panel.GROUPS]
    if args.workers == 1:
        parts = list(map(group, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            parts = list(pool.map(group, jobs))
    result = dict(kernel=standalone.KERNEL, manifests=pins, **combine(parts))
    if args.register:
        body = json.dumps(result, indent=2, allow_nan=False)
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            f.write(body+'\n')
    else:
        verify(result, saved)
    print(len(result['reports']), 'starts,', result['blind'], 'votes per instrument,',
          result['conditional'], 'conditional comparisons per test')
    for key, row in result['votes'].items():
        print(key, row['vote'], row['early'])
    for key, row in result['paths'].items():
        print(key, row['projection'], row['chi_p'], row['23']['cover'], row['19']['cover'])


if __name__ == '__main__':
    main()
