"""Bound the observable effect of many extra turns, including every private seal."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from . import panel, study


def count(tape, seal, hand, writes):
    """Count active and delivery turns separately. Every home seals exactly once."""
    n = len(seal)
    if (tape['lo'].shape != (writes, 3*n//2) or tape['lo'].shape != tape['hi'].shape
            or hand.shape != (max(seal), n) or min(seal) <= writes
            or max(seal) > writes+n):
        raise ValueError('inconsistent delivery counts')
    expected = np.arange(writes+1, len(hand)+1)[:, None] == seal
    np.testing.assert_array_equal(abs(hand[writes:]), expected)
    # A conservative integer bound on all actual |z|. No selection by trigger.
    z = int(np.ceil(np.max(abs(tape['lo']-tape['hi']))/3))
    return dict(openings=n*writes, delivery=int(seal.sum())-n*writes, port_bound=z)


def bound(rows):
    # Treat a pure delivery turn as z=0. One shared N for both levels.
    active = sum(row['openings'] for row in rows)
    delivery = sum(row['delivery'] for row in rows)
    z = max(row['port_bound'] for row in rows)
    item = study.ambiguity([dict(openings=active+delivery, port_bound=z)])
    return dict(active=active, delivery=delivery, **item)


def run(root, path):
    checked = json.loads(path.read_bytes())
    rows, digests = [], {}
    for level, keys in panel.KEYS.items():
        h = sha256()
        for key in keys:
            raw = (root/key/'manifest.json').read_bytes()
            h.update(sha256(raw).digest())
            entry = json.loads(raw)['joint']
            folder = root/key/'joint'/'records'/key
            if {k: booking.digest(folder/k) for k in booking.FILES} != entry['files']:
                raise ValueError('different record')
            with np.load(folder/'pass.npz') as tape, np.load(folder/'versions.npz') as book:
                seal = book['seal']
                if len(seal) != 20*4**level or any(
                        seal[r['receiver']] != r['seal'] for r in entry['receipts']):
                    raise ValueError('different seal')
                rows.append(count(tape, seal, book['hand'], entry['writes']))
        if h.hexdigest() != checked['levels'][str(level)]['manifests_sha256']:
            raise ValueError('different archive')
        digests[level] = h.hexdigest()
    return dict(manifests=digests, **bound(rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = run(args.root, args.study)
    args.out.write_bytes((json.dumps(result, indent=2)+'\n').encode())
