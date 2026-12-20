"""Reproduce the prefix forecasts and the conditional clock and electric tests."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from .. import trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh, predict, split
from . import audit, joint, meters, opening, panel, rates, routes, timing


def join(blocks):
    return {k:np.concatenate([part[k] for part in blocks]) for k in blocks[0]}


def read_part(root, name):
    base = root/name
    pins = {a:booking.digest(base/a/'manifest.json') for a in fresh.ARMS}
    learned = timing.calibration()
    rows, hands, readings, first, pairs = {}, [], [], [], []
    errors = np.zeros(3)
    records = split.deliveries(base, keys=panel.GROUPS[name], manifests=pins)
    for key, info, tape, spindle, loom in records:
        x = tape['lo']-tape['hi']
        circuit, words, flips = routes.inputs(info, x)
        initial = words[:, 0, 0].astype(int)//27-1
        np.testing.assert_array_equal(initial+1, info['initial_loads'])
        closes = (words[:, :, 2].astype(int)//3 % 3-1).T
        first.append(opening.measure(info['partners'], initial, closes,
                                     tape['close'], balance.design(info)[0]))
        choice, delta = circuit.select(words, flips)
        trips = circuit.windows(words, flips, choice)
        valid = delta is not None
        row = dict(status='selected' if valid else choice, reports=len(x),
                   trips=[asdict(t) for t in trips])
        if valid:
            contact = int(circuit.index[choice.gate])
            target = meters.readings(info, tape, words, delta, choice)
            readings.append(target)
            err = audit.verify(info, tape, words, choice, contact, target)
            errors[0] = max(errors[0], err)
            row.update(contact=contact, sign=int(delta[choice.A, choice.back]))
        if trips:
            design, err = timing.designs(info, x, spindle != 0, trips, learned)
            errors[1:] = np.maximum(errors[1:], err)
            design['primary'] = (design['selected'] < 2) & valid
            tables = joint.predictions(design)
            design['bits'] = timing.answers(design, spindle, loom)
            pairs.append({k:joint.score(v, design['bits'][use, j])
                          for k, (v, use, j) in tables.items()})
            hands.append(design)
            row['coverage'] = design['span'].tolist()
        rows[key] = row
    if list(rows) != panel.GROUPS[name]:
        raise ValueError('incomplete panel')
    return (pins, rows, readings, np.array(first), join(hands) if hands else None, errors,
            join(pairs) if pairs else None)


def summarize(parts):
    manifests, cases, measured, first, hands, errors, pairs = zip(*parts, strict=True)
    records = {k:v for block in cases for k, v in block.items()}
    encoded = json.dumps(records, sort_keys=True, separators=(',', ':')).encode()
    report = dict(kernel=standalone.KERNEL, receivers=[0, 319],
                  calibration=booking.digest(predict.HERE/'learned.json'),
                  manifests=dict(zip(panel.GROUPS, manifests, strict=True)),
                  markers_sha256=sha256(encoded).hexdigest(),
                  primary=Counter(r['status'] for r in records.values()),
                  early_stops={str(k):sum(r['reports'] < k for r in records.values())
                               for k in opening.HORIZONS},
                  opening=opening.summary(np.concatenate(first)),
                  meters=meters.summary([r for group in measured for r in group]),
                  max_error=np.max(errors, axis=0).tolist())
    items = [b for b in hands if b is not None]
    if items:
        data = join(items)
        span = data['span']
        combined = join([b for b in pairs if b is not None])
        report['paired'] = {name:joint.bound(samples) for name, samples in combined.items()}
        report.update(pairs=len(span), clocks=rates.summary(data),
                      both_covered=int(np.sum((span[:, :, 0] == span[:, :, 1]).all(axis=1))),
                      both_reset=int(np.sum(span[:, :, 2].all(axis=1))))
    return report, encoded


def run(root, workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(read_part, root, name) for name in panel.GROUPS]
        return summarize([job.result() for job in jobs])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--markers', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    report, encoded = run(args.root, args.workers)
    if args.markers:
        args.markers.write_bytes(encoded)
    body = json.dumps(report, indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
