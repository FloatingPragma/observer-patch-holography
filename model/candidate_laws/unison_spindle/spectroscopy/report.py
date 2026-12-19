"""Reproduce the two spectrum checks from the same delivered settings."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock, growing_view, trial_booking
from ..paired_signals import standalone
from ..registration import counterflow, drift, fresh, predict, split
from . import bands, booking, impulse, spatial

CALIBRATION = predict.HERE/'paired_phase.json'


def hands(samples):
    fit = json.loads(CALIBRATION.read_bytes())['fit']
    pairs, signs, counts, _ = counterflow.collect([samples])
    result = {}
    for j, arm in enumerate(fresh.ARMS):
        y = fit[arm]['angles'][1]
        x = clock.LOW if arm == 'spindle' else 0.
        result[arm] = drift.table(pairs, signs[:, :, j], x, y)
    return dict(pairs=counts['pairs'], by_wait=np.bincount(pairs['idle']@[2, 1], minlength=4).tolist(),
                calibration=trial_booking.digest(CALIBRATION), laws=result)


def evaluate(root, ldc, pins):
    """Reuse the same transfers and verified copies for every prospective check."""
    records, samples, counts = [], [], {}
    for key, info, tape, h, alt in split.deliveries(root, keys=booking.KEYS, manifests=pins):
        records.append((key, info, tape))
        *rows, counts[key] = counterflow.panel(info, tape, h, alt)
        samples.append(rows)
    trial = (*map(np.concatenate, zip(*samples, strict=True)), counts)
    return dict(manifests=pins, kernel=standalone.KERNEL, chart=spatial.CHART,
                earlier_manifest=growing_view.PINS['check'],
                earlier=bands.group(bands.archived(), ldc),
                prospective=bands.group(records, ldc, stop=24),
                loop=impulse.group(records), hands=hands(trial))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    manifests = json.loads(Path(__file__).with_suffix('.json').read_bytes())['manifests']
    print(json.dumps(evaluate(args.root, args.ldc, manifests), indent=2, allow_nan=False))
