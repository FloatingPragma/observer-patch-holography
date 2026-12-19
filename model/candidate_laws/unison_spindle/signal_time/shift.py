"""Measure shifts of repeated Spindle responses from the delivered loops and contacts."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..spectroscopy import drive
from . import experiment, repeat, results, waveform


def observe(pair, labels, fields, meters, groups):
    u, t, _ = pair
    span = int(u-t)
    if not 32 <= span <= 100:
        raise ValueError('unsupported interval')
    true = int(2*labels[0]+labels[1])
    bands = []
    for tag in ('near', 'far'):
        sends = []
        for bit, start in enumerate((t, u)):
            other = true ^ (2-bit)
            take = slice(start+1, start+49)
            channels = []
            for field, meter, pick in zip(fields, meters, groups[tag], strict=True):
                a, b = [field[i, take][:, pick].reshape(48, -1) for i in (true, other)]
                y = meter[take][:, pick].reshape(48, -1)
                move = .01*span if tag == 'far' and bit == 1 else 0.
                channels.append(waveform.scores((a+b)/2, (a-b)/2, y, move))
            sends.append(channels)
        bands.append(sends)
    return span, np.asarray(bands)


def report(series):
    durations, scores = zip(*series.values(), strict=True)
    observed = np.asarray(scores)
    answer = {}
    for j, name in enumerate(results.NAMES):
        group = observed[:, :, :, j] if j < 2 else observed.sum(axis=3)
        answer[name] = dict(
            fraction=waveform.compare(group, durations, scaled=True),
            reports=waveform.compare(group, durations, scaled=False),
            control=waveform.compare(group, durations, scaled=True, control=True))
    return answer


def summarize(arms):
    first, other = arms.values()
    if first.keys() != other.keys():
        raise ValueError('unmatched forecasts')
    return dict(intervals={key:t for key, (t, _) in first.items()},
                **{name:report(series) for name, series in arms.items()})


def run(archive, other, fresh, native, angles, receivers, ldc):
    drive.verify(ldc)
    checked = json.loads((results.HERE/'timing.json').read_bytes())
    prior = json.loads((results.HERE/'repeat.json').read_bytes())
    arms = dict(standalone={}, alternate={})
    batches = [(experiment.archive(archive, other), checked['archive']),
               (experiment.fresh(fresh, checked['manifests']), checked['fresh']),
               (repeat.earlier(native, angles, receivers), prior)]
    for records, saved in batches:
        seen = set()
        for key, info, tape, *_ in records:
            if key in seen:
                raise ValueError('duplicate disclosure')
            seen.add(key)
            packet = experiment.disclose(info, tape)
            if isinstance(packet, str):
                if saved['omitted'].get(key) != packet:
                    raise ValueError('selection changed')
                continue
            layout, _, pair, _ = packet
            u, t, e = pair
            item = saved['cases'][key]
            labels = experiment.word_at(tape, pair)
            if (item['labels'] != [t+1, u+1] or item['edge'] != e
                    or labels.tolist() != item['word'] or key in arms['standalone']):
                raise ValueError('different messages')
            groups = dict(experiment.groups(layout, e))
            meters = experiment.observed(tape)
            for series, fields in zip(arms.values(), experiment.forecasts(*packet, ldc), strict=True):
                series[key] = observe(pair, labels, fields, meters, groups)
        if seen != saved['cases'].keys() | saved['omitted'].keys():
            raise ValueError('incomplete replay')
    return summarize(arms)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('archive', 'other', 'fresh', 'native', 'angles', 'receivers', 'ldc'):
        parser.add_argument(name, type=Path)
    print(json.dumps(run(**vars(parser.parse_args())), allow_nan=False, separators=(',', ':')))
