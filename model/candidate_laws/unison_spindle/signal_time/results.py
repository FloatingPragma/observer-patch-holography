"""Report timing bounds separately from the received answers."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ..paired_signals import choice, standalone
from ..spectroscopy import drive
from . import channel, experiment

HERE = Path(__file__).parent
NAMES = ('loops', 'electric', 'joint')


def compare(pair, actual, alternate, meters, groups, labels):
    u, t, e = pair
    result = {}
    discrepancies = [float(abs(a-b).max()) for a, b in zip(actual, alternate, strict=True)]
    initial = max(float(abs(a[:, :24]-b[:, :24]).max())
                  for a, b in zip(actual, alternate, strict=True))
    if initial > 1.e-6:
        raise ArithmeticError('different early response')
    for band, masks in groups.items():
        window = {}
        for bit, start in enumerate((t, u)):
            take = slice(start+1, start+1+choice.LONG)
            data = [meter[take][:, mask] for meter, mask in zip(meters, masks, strict=True)]
            if any(len(x) != choice.LONG for x in data):
                raise ValueError('incomplete observation')
            sizes = [item.size for item in data]
            sizes.append(sum(sizes))
            for mode, fields in [('known', actual), ('offset', actual), ('alternate', alternate)]:
                panels = [channel.distances(field[:, take][:, :, mask], y, centred=mode == 'offset')
                          for field, mask, y in zip(fields, masks, data, strict=True)]
                panels.append(tuple(a+b for a, b in zip(*panels, strict=True)))
                for name, (d, loss), n in zip(NAMES, panels, sizes, strict=True):
                    output = channel.time(d, loss, bit)
                    row = window.setdefault(name, [dict(), dict()])[bit]
                    row[mode] = [output['times'][str(r)][:3] for r in channel.RISKS]
                    if mode == 'known':
                        truth = int(2*labels[0]+labels[1])
                        row['end'] = output['final'][0]
                        row['tail'] = channel.residual(loss[-1, truth], n)
        result[band] = window
    return dict(edge=int(e), labels=[int(t+1), int(u+1)], word=labels.tolist(),
                early_error=initial, discrepancy=discrepancies, bands=result)


def evaluate(records, ldc):
    cases = {}
    omitted = {}
    for key, info, tape, *_ in records:
        if key in cases or key in omitted or info['level'] != 2:
            raise ValueError('different or repeated sphere')
        packet = experiment.disclose(info, tape)
        if isinstance(packet, str):
            omitted[key] = packet
            continue
        layout, _, pair, _ = packet
        groups = dict(experiment.groups(layout, pair[2]))
        actual, other = experiment.forecasts(*packet, ldc)
        labels = experiment.word_at(tape, pair)
        cases[key] = compare(pair, actual, other, experiment.observed(tape), groups, labels)
        cases[key]['homes'] = experiment.reader.layout(layout).pair[pair[2]].tolist()
    return receipt(cases, omitted)


def receipt(cases, omitted):
    rows = [row for item in cases.values() for band in item['bands'].values()
            for group in band.values() for row in group]
    minimum = min((row['tail'] for row in rows), default=None)
    return dict(counts=dict(Counter(omitted.values()), included=len(cases)),
                omitted=omitted, tests=len(rows), minimum=minimum,
                residual_failure=bool(rows and minimum < .01/len(rows)), cases=cases)


def change(first, second):
    """Bounds for second minus first. A missing upper end is right censored."""
    lo, hi = first
    a, b = second
    return [None if hi is None or a is None else a-hi,
            None if b is None or lo is None else b-lo]


def table(row, name, mode='known', risk=.01):
    bounds = {}
    wrong = []
    for band, record in row['bands'].items():
        readings = [entry[mode][channel.RISKS.index(risk)] for entry in record[name]]
        bounds[band] = [item[:2] for item in readings]
        for j, (_, _, answer) in enumerate(readings):
            if answer is not None and answer != row['word'][j]:
                wrong.append([band, j+1])
    gaps = [change(a, b) for a, b in zip(bounds['near'], bounds['far'], strict=True)]
    return dict(bounds=bounds, gaps=gaps, shift=change(*gaps), wrong=wrong)


def run(archive, other, fresh, ldc, pins):
    drive.verify(ldc)
    checked = evaluate(experiment.archive(archive, other), ldc)
    separate = evaluate(experiment.fresh(fresh, pins), ldc)
    return dict(kernel=standalone.KERNEL, manifests=pins, archive=checked, fresh=separate)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('archive', 'other', 'fresh', 'ldc'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    pins = json.loads((HERE/'timing.json').read_bytes())['manifests']
    print(json.dumps(run(args.archive, args.other, args.fresh, args.ldc, pins),
                     allow_nan=False, separators=(',', ':')))
