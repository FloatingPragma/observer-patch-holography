"""Generate the six preassigned L2 conditions with the pinned Collider."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison import versions
from ...unison_dwell.read import receive
from .. import law, trial_booking as booking
from .apparatus import Experiment

SEEDS = tuple(range(114093, 122093, 1000))
CONDITIONS = {
    f'{name}-{arm}': Experiment(enabled, polarity)
    for name, enabled in [('native', False), ('feedback', True)]
    for arm, polarity in [('quiet', 0), ('plus', 1), ('minus', -1)]
}


def key(seed, name):
    return f'L2-{seed}-{name}'


def settle(root, collider, seed, name):
    instrument = CONDITIONS[name]
    setting = None if instrument == Experiment(False, 0) else instrument
    log, tape, book = law.settle(2, seed, collider, experiment=setting)
    versions.audit(log, tape, book)
    ref = law.settle(2, seed, experiment=setting)
    if log != ref[0]:
        raise ValueError('forward record differs from NumPy')
    for actual, expected in zip((tape, book), ref[1:], strict=True):
        if actual.keys() != expected.keys():
            raise ValueError('different record columns')
        for col in actual:
            np.testing.assert_array_equal(actual[col], expected[col], strict=True)
    label = key(seed, name)
    folder = root/'records'/label
    folder.mkdir(parents=True, exist_ok=False)
    (folder/'home.json').write_bytes((json.dumps(log, sort_keys=True, separators=(',', ':'))+'\n').encode())
    np.savez_compressed(folder/'pass.npz', **tape)
    np.savez_compressed(folder/'versions.npz', **book)
    receipts = receive(folder)[3]
    row = dict(collider=booking.KERNEL, setting=asdict(instrument), seed=seed,
               writes=log['passes'], strict=log['strict_repairs'],
               files={f:booking.digest(folder/f) for f in booking.FILES}, receipts=receipts)
    print(label, row['writes'], row['strict'], flush=True)
    return label, row


def generate(root, collider, workers):
    pin = subprocess.check_output(['git', '-C', collider, 'rev-parse', 'HEAD'], text=True).strip()
    if pin != booking.KERNEL:
        raise ValueError('wrong Collider revision')
    subprocess.run(['git', '-C', collider, 'diff', '--exit-code', 'HEAD', '--',
                    'docs/arc/kernel', 'tools/arc.mjs'], check=True)
    root.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(settle, root, collider, seed, name)
                for seed in SEEDS for name in CONDITIONS]
        manifest = dict(job.result() for job in jobs)
    (root/'manifest.json').write_bytes((json.dumps(manifest, indent=2)+'\n').encode())
    subprocess.run(['node', law.HERE/'delivery.mjs', collider, root], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('collider', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    generate(args.root, args.collider, args.workers)
