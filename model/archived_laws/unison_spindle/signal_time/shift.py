"""Measure shifts of repeated Spindle responses from the delivered loops and contacts."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..spectroscopy import drive
from . import experiment, mixture, repeat, results, waveform


def observe(pair, labels, fields, meters, groups, *, varying=False):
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
                if varying:
                    channels.append(((a+b)/2, (a-b)/2, y))
                else:
                    channels.append(waveform.scores((a+b)/2, (a-b)/2, y, move))
            if varying:
                sends.append(mixture.record(*(np.column_stack(arrays)
                                              for arrays in zip(*channels, strict=True))))
            else:
                sends.append(channels)
        bands.append(mixture.station(*sends, span) if varying else sends)
    return span, bands if varying else np.asarray(bands)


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


def decisions():
    measured = json.loads((results.HERE/'timing.json').read_bytes())
    earlier = json.loads((results.HERE/'repeat.json').read_bytes())
    marks = {key:results.table(case, 'joint') for tag in ('archive', 'fresh')
             for key, case in measured[tag]['cases'].items()}
    marks.update({key:case['timing']['joint'] for key, case in earlier['cases'].items()})
    if any(row['shift'][0] != row['shift'][1] for row in marks.values()):
        raise ValueError('ambiguous observed shift')
    return {key:row['shift'][0] for key, row in marks.items()}


def summarize(arms, *, varying=False):
    first, other = arms.values()
    if first.keys() != other.keys():
        raise ValueError('unmatched forecasts')
    if varying:
        marks = decisions()
        if first.keys() != marks.keys():
            raise ValueError('incomplete timing records')
        return {name:mixture.summary(series, marks) for name, series in arms.items()}
    return dict(intervals={key:t for key, (t, _) in first.items()},
                **{name:report(series) for name, series in arms.items()})


def run(archive, other, fresh, native, angles, receivers, ldc, *, varying=False):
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
                series[key] = observe(pair, labels, fields, meters, groups, varying=varying)
        if seen != saved['cases'].keys() | saved['omitted'].keys():
            raise ValueError('incomplete replay')
    return summarize(arms, varying=varying)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--varying', action='store_true')
    for name in ('archive', 'other', 'fresh', 'native', 'angles', 'receivers', 'ldc'):
        parser.add_argument(name, type=Path)
    print(json.dumps(run(**vars(parser.parse_args())), allow_nan=False, separators=(',', ':')))
