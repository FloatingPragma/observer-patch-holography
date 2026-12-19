"""Read the reference and matched control once per booking."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from .. import trial_booking
from ..registration import fresh, local_turn, split
from . import electric, hands, journeys

SOURCE = Path(local_turn.__file__).with_suffix('.json')


def settings():
    fit = json.loads(local_turn.LEARNED.read_bytes())
    angles = np.array([fit[arm]['constant']['angles'] for arm in fresh.ARMS])
    # As in registration.intervals, scale the representatives nearest zero.
    return np.angle(np.exp(1j*angles))


def panel(record, angles):
    key, info, tape, h, alt = record
    trips, roles, owner, counts = journeys.select(info, h != 0)
    m, v, flux, edges = electric.fuse(info, tape, h != 0, len(owner))
    meters = electric.estimate(trips, m, v, flux, edges)
    readings = hands.compare(info, tape, h, alt, angles, roles, owner, edges)
    if sum(counts.values()) != 2*counts['first_returns']:
        raise ValueError('unreported journey')
    counts['vacancies'] = sum(t[0] == -1 for t in trips)
    return key, counts, meters, readings


def summary(panels):
    keys, counts, meters, readings = zip(*panels, strict=True)
    if list(keys) != local_turn.KEYS:
        raise ValueError('missing or reused history')
    totals = Counter()
    for c in counts:
        totals.update(c)
    return dict(source=trial_booking.digest(SOURCE), counts=dict(totals),
                meters=electric.summary(meters), hands=hands.summary(readings, settings()))


def records(root):
    source = json.loads(SOURCE.read_bytes())
    if source['calibration'] != trial_booking.digest(local_turn.LEARNED):
        raise ValueError('changed calibration')
    return split.deliveries(root, keys=local_turn.KEYS, manifests=source['manifests'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    angles = settings()
    result = summary(panel(record, angles) for record in records(args.root))
    print(json.dumps(result, indent=2, allow_nan=False))
