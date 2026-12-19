"""Reverse the test on the earlier bookings with separate pulses and a weak hand."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock, clock_trial as trial, trial_booking as booking
from ..return_clock import audit
from . import prefix, read, signals, support

HERE = Path(__file__).parent


def report(first, repeat):
    data = []
    digests = []
    count, log_test, radius = 0, 0., 0.
    for folder, name in ((first, 'manifest.json'), (repeat, 'repeat_manifest.json')):
        path = folder/'manifest.json'
        if path.read_bytes() != (HERE.parent/'return_clock'/name).read_bytes():
            raise ValueError('wrong control records')
        digests.append(booking.digest(path))
        for key, row in json.loads(path.read_bytes()).items():
            observed = trial.read(folder, key, row)
            budgets = []
            audit.replay(folder/'records'/key, True, budgets=budgets)
            d, reverse = read.one(*observed, reverse=True, budgets=budgets)
            radius = max(radius, reverse['radius'])
            data.append(d)
            count += reverse['count']
            log_test += reverse['log_test']
    all_signs = np.concatenate(data)
    charged = all_signs[all_signs['charge'] != 0]
    return dict(manifests=digests, prefix=dict(count=count, log_test=log_test, radius=radius),
                charged=compare(charged), all=compare(all_signs))


def compare(d):
    """Use the declared rate in each arm. Reverse the numerator too."""
    a, b, c = signals.ordered(d)
    x = clock.LOW
    separate = signals.chance(d, a+b*np.exp(-1j*x)+c*np.exp(-1j*clock.RHO*x))
    joint = signals.chance(d, signals.Joint(d).amplitude(x))
    return prefix.score(np.stack([separate, joint])[:, None, :],
                        np.where(d['plus'], 1, -1)[None, :], support.ERROR)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('repeat', type=Path)
    args = parser.parse_args()
    print(json.dumps(report(args.first, args.repeat), indent=2))
