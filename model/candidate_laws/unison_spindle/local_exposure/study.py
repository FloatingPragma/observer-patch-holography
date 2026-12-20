"""Evaluate the fixed panel on Spindle and Loom active deliveries."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import trial_booking
from ..registration import predict
from . import audit, blind, exposure, hands, panel, ratio, stations


def read_one(job):
    root, key, expected, check = job
    proof, info, tape, signs = panel.read(root, key, expected)
    homes = stations.stations(info['faces'])
    k, pairs = stations.measurements(info, tape, homes)
    contrast = tape['lo']-tape['hi']
    angular = stations.angular(info, contrast, signs, homes)
    validation = {}
    if check:
        validation = dict(field=audit.meters(info, tape, homes, k, pairs),
                          phases=audit.phases(info, contrast, signs, angular))
    return dict(key=key, proof=proof, passes=info['passes'], homes=homes.tolist(),
                sites=len(homes), pairs=pairs, covariance=k, angular=angular,
                validation=validation)


def summarize(records):
    if [r['key'] for r in records] != list(panel.KEYS):
        raise ValueError('incomplete panel')
    if not all(r['homes'] == records[0]['homes'] for r in records):
        raise ValueError('changed chart')
    result = dict(plan=panel.PLAN, kernel=panel.standalone.KERNEL, receivers=[0, 319],
                  homes=records[0]['homes'], passes=[r['passes'] for r in records],
                  manifests=panel.digest([r['proof'] for r in records]),
                  calibration=trial_booking.digest(predict.HERE/'learned.json'),
                  checked={r['key']: r['validation'] for r in records if r['validation']})
    for code, (s, l) in stations.DESIGNS.items():
        used = [r for r in records if r['passes'] >= s+l+3]
        if not used:
            raise ValueError('no eligible histories')
        covariance = np.concatenate([r['covariance'] for r in used])
        force, decoded, measured, checks = {}, {}, {}, {}
        for order in stations.ORDERS:
            raw = np.concatenate([r['pairs'][code, order] for r in used])
            spans = stations.intervals(s, l, order)
            # The reader always gets the earlier measurement first.
            chronological = raw if spans[0][0] < spans[1][0] else raw[:, ::-1]
            decoded[order] = blind.infer(chronological.copy(), covariance)
            measured[order] = {
                name: [exposure.read(block.copy(), covariance, swap)
                       for block in chronological.transpose(1, 0, 2, 3)]
                for name, swap in [('close', False), ('open', True)]
            }
            lengths = np.array([b-a for a, b in spans])
            force[order] = ratio.comparisons(raw, covariance, lengths)
            checks[order] = exposure.calibration(raw, covariance, lengths)
        result[code] = dict(starts=len(used), stations=len(covariance),
                            meters=force, hidden=decoded, hands=hands.compare(used, s, l),
                            exposure=measured, checks=checks)
    return result


def run(root, workers):
    pins = panel.pins()
    jobs = [(root, key, pins[key], i % 16 == 0) for i, key in enumerate(panel.KEYS)]
    with ProcessPoolExecutor(workers) as pool:
        return summarize(list(pool.map(read_one, jobs)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.write_text(json.dumps(run(args.root, args.workers), allow_nan=False,
                                    indent=2)+'\n', encoding='utf-8')
