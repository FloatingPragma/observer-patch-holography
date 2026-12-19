"""Evaluate the two registered plans on a matched panel, once per delivered field."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh, split
from ..two_readings import study as checks
from . import hands, meters, panel, score, shape, signs

RECEIPT = Path(__file__).with_suffix('.json')


def analyse(root, keys, manifests):
    runs = []
    layouts = {}
    cases = {d: [] for d in signs.WEIGHTS}
    profiles = ([], [])
    observations = {}
    for _, info, tape, h, control in split.deliveries(root, keys=keys, manifests=manifests):
        if not runs:
            chart = meters.Chart.from_report(info)
            fixed = info['faces']
            layouts = {d: signs.Design.from_chart(chart, d) for d in cases}
            pair = shape.shells(chart, layouts[2])
            sites = hands.stations(info, pair)
            observations = {name: [] for name in sites}
            layouts['inner'] = pair[0]
            cases['inner'] = []
        if info['faces'] != fixed or info['level'] != 2:
            raise ValueError('changed instrument placement')
        run = meters.Meters.read(info, tape, chart)
        runs.append(run)
        if len(run.close):
            z, even = signs.first(info, tape)
            if len(run.close) >= 12:
                for d, layout in layouts.items():
                    count = int(even[layout.sources].sum())
                    cases[d].append((count, layout.contributions(z, even, tape)))
                for group, layout in zip(profiles, pair, strict=True):
                    group.append(shape.measure(layout, z, even, tape))
                rows = hands.reset_intervals(info, tape, h != 0, sites)
                for name, data in rows.items():
                    y = dict(spindle=hands.answers(data, h), loom=hands.answers(data, control))
                    observations[name].append((data, y))
    data = meters.Panel.collect(runs)
    sizes = np.array([len(run.close) for run in runs])
    comparisons = score.scores(data, chart)
    distance = {str(d): signs.report(layout, cases[d], len(keys))
                for d, layout in layouts.items()}
    clocks = hands.report(sites, observations) if profiles[0] else None
    return dict(kernel=standalone.KERNEL, manifests=manifests, reports=sizes.tolist(), clocks=clocks,
                predicted=int(np.maximum(sizes-3, 0).sum()), scored=len(data.start),
                signs=distance, shape=shape.report(profiles), **comparisons)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.register:
        pins = {k: booking.digest(args.root/k/'manifest.json') for k in fresh.ARMS}
    else:
        saved = json.loads(RECEIPT.read_bytes())
        pins = saved['manifests']
    result = analyse(args.root, panel.KEYS, pins)
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    else:
        checks.compare(result, saved)
    print(len(result['reports']), 'starts,', result['scored'], 'complete windows')
    for key in ('local', 'out', 'in'):
        print(key, result['panels'][key+'_4_all'])
    for d, item in result['signs'].items():
        print(d, [item[k]['z'] for k in ('loop', 'electric', 'early_loop', 'early_electric')
                  if k in item])


if __name__ == '__main__':
    main()
