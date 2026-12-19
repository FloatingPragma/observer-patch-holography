"""Replay both independent field guides, the direct comparison and the traveller's hand."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from .. import trial_booking
from ..paired_signals import standalone
from ..registration import fresh as paired, local_turn, split
from . import direct, fresh, gain, private_contacts, report, waiting

HERE = Path(__file__).parent


def read(record, *, hands):
    field = private_contacts.sample(record)
    signs = waiting.sample(record, field[-1], report.settings()) if hands else None
    return field, signs


def summary(panels, pins, *, repeat):
    field, signs = zip(*panels, strict=True)
    keys, b, counts, data = private_contacts.combine(field)
    if keys != (fresh.KEYS if repeat else local_turn.KEYS):
        raise ValueError('incomplete settlement panel')
    result = dict(kernel=standalone.KERNEL, manifests=pins, histories=len(keys),
                  counts=dict(counts), force=direct.estimate(data, b),
                  guided={k:gain.estimate(data, b, k) for k in gain.GUIDES})
    if repeat:
        hand = waiting.summary(signs, report.settings())
        if hand['paired'][1] != result['force']['quiet']['n']:
            raise ValueError('unmatched quiet contacts')
        result.update(hand=hand, calibration=trial_booking.digest(local_turn.LEARNED))
    return result


def measure(root, repeat, jobs=1):
    from functools import partial
    if repeat:
        pins = {k:trial_booking.digest(root/k/'manifest.json') for k in paired.ARMS}
        saved = HERE/'repeat.json'
        if saved.exists():
            expected = json.loads(saved.read_bytes())
            if (expected['kernel'] != standalone.KERNEL or pins != expected['manifests']
                    or trial_booking.digest(local_turn.LEARNED) != expected['calibration']):
                raise ValueError('different repeat or calibration')
        records = split.deliveries(root, keys=fresh.KEYS, manifests=pins)
    else:
        source = json.loads(report.SOURCE.read_bytes())
        if source['kernel'] != standalone.KERNEL:
            raise ValueError('different archive kernel')
        pins = source['manifests']
        records = report.records(root)
    process = partial(read, hands=repeat)
    if jobs == 1:
        return summary(map(process, records), pins, repeat=repeat)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return summary(pool.map(process, records, chunksize=2), pins, repeat=repeat)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--repeat', action='store_true')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(measure(args.root, args.repeat, args.jobs), indent=2, allow_nan=False))
