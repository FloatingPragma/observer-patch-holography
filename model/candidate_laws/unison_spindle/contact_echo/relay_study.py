"""Run the four-assignment relay test on the two receivers' delivered histories."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh, predict, split
from . import joint, panel, rates, relay, relay_force, relay_signals as signals, study, timing


def score(info, tape, h, g, learned):
    z, assignments, labels = relay.select(info, tape)
    if assignments is None:
        return dict(status=z), None
    measured = signals.read(info, z, tape, assignments, labels)
    hidden = signals.hidden(info, z, tape, assignments, labels)
    data, error = timing.designs(info, tape['lo']-tape['hi'], h != 0, [z], learned)
    scores = joint.predictions(data)
    data['bits'] = timing.answers(data, h, g)
    paired = {name:joint.score(rows, data['bits'][use, j])
              for name, (rows, use, j) in scores.items()}
    row = dict(status='selected', relay=asdict(z), assignment=labels,
               reports=info['passes'], span=data['span'][0].tolist())
    force = relay_force.sample(info, tape, z, assignments[labels][0])
    return row, (measured, hidden, data, error, paired, force)


def read_part(root, name):
    base = root/name
    pins = {a:booking.digest(base/a/'manifest.json') for a in fresh.ARMS}
    learned = timing.calibration()
    rows, records = {}, []
    for key, info, tape, h, g in split.deliveries(base, keys=panel.RELAYS[name], manifests=pins):
        rows[key], data = score(info, tape, h, g, learned)
        if data is not None:
            records.append(data)
    return pins, rows, records


def intervals(values):
    return {'min':min(values), 'median':float(np.median(values)), 'max':max(values)}


def summarize(parts):
    manifests, cases, blocks = zip(*parts, strict=True)
    records = {k:v for block in cases for k, v in block.items()}
    encoded = json.dumps(records, sort_keys=True, separators=(',', ':')).encode()
    report = dict(kernel=standalone.KERNEL, receivers=[0, 319],
                  calibration=booking.digest(predict.HERE/'learned.json'),
                  manifests=dict(zip(panel.RELAYS, manifests, strict=True)),
                  markers_sha256=sha256(encoded).hexdigest(),
                  selection=Counter(r['status'] for r in records.values()))
    accepted = [r for r in records.values() if r['status'] == 'selected']
    if not accepted:
        return report, encoded
    events = [relay.Relay(**r['relay']) for r in accepted]
    measured, challenges, signs, error, paired, forces = zip(
        *(row for block in blocks for row in block), strict=True)
    data = study.join(signs)
    report.update(assignments=Counter('%d%d' % tuple(r['assignment']) for r in accepted),
                  steps=intervals([z.steps for z in events]),
                  before=intervals([z.local-z.release for z in events]),
                  to_return=intervals([z.back-z.release for z in events]),
                  meters=signals.report(measured), max_error=np.max(error, axis=0).tolist(),
                  impulse=relay_force.report(forces),
                  hands={k:rates.compare(data, data['selected'] == j)
                         for j, k in enumerate(('A', 'B'))},
                  paired={k:joint.bound(v) for k, v in study.join(paired).items()})
    eligible = [v for v in challenges if v is not None]
    report['hidden'] = dict(short=len(accepted)-len(eligible))
    for k in signals.INSTRUMENTS:
        report['hidden'][k] = {
            'active':signals.votes([v[k] for x, v in eligible if x]),
            'blank':signals.votes([v[k] for x, v in eligible if not x], control=True)}
    return report, encoded


def run(root, workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(read_part, root, name) for name in panel.RELAYS]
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
