"""Repeat the free gain comparison on the separate held-charge bookings."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..registration import local_turn, split
from ..spectroscopy import drive
from . import average, experiment, results, shift


def readings(records, ldc):
    for key, info, tape, *_ in records:
        packet = experiment.disclose(info, tape)
        if isinstance(packet, str):
            yield key, packet
            continue
        layout, _, pair, _ = packet
        groups = dict(experiment.groups(layout, pair[2]))
        hands = experiment.reader.layout(layout).pair[pair[2]].tolist()
        yield key, (pair, experiment.word_at(tape, pair), experiment.forecasts(*packet, ldc),
                    experiment.observed(tape), groups, hands)


def mean(cases):
    shifts = [[x/span if x is not None else None for x in bounds]
              for bounds, span in cases]
    return [None if None in col else float(np.mean(col)) for col in zip(*shifts, strict=True)]


def report(rows):
    observed, omitted, changed = {}, {}, {}
    samples = dict(standalone={}, alternate={})
    for key, reading in rows:
        if key in observed or key in omitted:
            raise ValueError('reused settlement')
        if isinstance(reading, str):
            omitted[key] = reading
            continue
        pair, word, fields, meters, groups, homes = reading
        case = results.compare(pair, *fields, meters, groups, word)
        for series, field in zip(samples.values(), fields, strict=True):
            series[key] = shift.observe(pair, word, field, meters, groups, varying=True)
        a = results.table(case, 'joint')
        b = results.table(case, 'joint', mode='alternate')
        observed[key] = dict(edge=int(pair[2]), homes=homes, labels=case['labels'],
                             word=case['word'], timing=a)
        if a != b:
            changed[key] = b
    if observed.keys() | omitted.keys() != set(local_turn.KEYS) or not observed:
        raise ValueError('incomplete panel')
    means, intervals = {}, {}
    for name, series in samples.items():
        marks = [(changed[k] if k in changed and name == 'alternate' else row['timing'])['shift']
                 for k, row in observed.items()]
        means[name] = mean([(m, span) for m, (span, _) in zip(marks, series.values(), strict=True)])
        intervals[name] = average.interval(series)
    return dict(mean_mark=means, free_gain=intervals, cases=observed, alternate=changed,
                omitted=omitted)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    drive.verify(args.ldc)
    pins = json.loads(Path(local_turn.__file__).with_suffix('.json').read_bytes())['manifests']
    records = split.deliveries(args.root, keys=local_turn.KEYS, manifests=pins)
    print(json.dumps(report(readings(records, args.ldc)), separators=(',', ':'), allow_nan=False))
