"""Run, replay and bind complete settlements at the two receivers."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import clock_trial
from ..paired_signals import standalone
from ..registration import fresh

HERE = Path(__file__).parent
KEYS = tuple(f'L2-{18300093+1000*i}' for i in range(128))
PLAN = '001ec07de4cff615ab3568dbea803975eaee1978f833882df4713ac8053db5d0'


def digest(record):
    """Cover both sets of receipts and the individual file digests across hosts."""
    return sha256(json.dumps(record, sort_keys=True, separators=(',', ':'),
                             allow_nan=False).encode()).hexdigest()


def read(root, key, expected=None):
    """Check all six files, seals and both copies of each measured sign."""
    folder = root/key
    entry = json.loads((folder/'manifest.json').read_bytes())
    proof = digest(entry)
    if expected is not None and proof != expected:
        raise ValueError(f'changed manifest for {key}')
    if entry['key'] != key or entry['ldc'] != standalone.KERNEL or entry['plan'] != PLAN:
        raise ValueError('wrong preparation, simulator or design')
    fresh.check({a: {key: entry[a]} for a in fresh.ARMS}, [key])
    for arm in fresh.ARMS:
        book = json.loads((folder/arm/'records'/key/'home.json').read_bytes())
        if key != f"L2-{book['seed']}" or book['level'] != 2:
            raise ValueError('booking mismatch')
    one, two = [clock_trial.read(folder/a, key, entry[a]) for a in fresh.ARMS]
    info, tape, signs = one
    if two[0] != info or tape.keys() != two[1].keys() or len(info['faces']) != 320:
        raise ValueError('incompatible active histories')
    for column in tape:
        np.testing.assert_array_equal(tape[column], two[1][column])
    np.testing.assert_array_equal(signs != 0, two[2] != 0)
    return proof, info, tape, np.stack((signs, two[2]))


def generate(job):
    """A completed measurement is a checkpoint. Verify it before reusing it."""
    root, ldc, key = job
    folder = root/key
    folder.mkdir(exist_ok=True, parents=True)
    file = folder/'manifest.json'
    if not file.exists():
        entry = dict(key=key, ldc=standalone.KERNEL, plan=PLAN)
        for arm in fresh.ARMS:
            dest = folder/arm
            if not (dest/'records'/key).exists():
                standalone.run(dest, ldc, [key], arm=arm)
            entry[arm] = fresh.deposit(dest, arm, ldc, [key])[key]
        fresh.check({a: {key: entry[a]} for a in fresh.ARMS}, [key])
        file.write_text(json.dumps(entry, indent=2), encoding='utf-8')
    return key, read(root, key)[0]


def verify_plan():
    text = (HERE/'PLAN.md').read_text(encoding='utf-8')
    if sha256(text.encode()).hexdigest() != PLAN:
        raise ValueError('changed local design')


def pins():
    verify_plan()
    data = json.loads((HERE/'panel.json').read_bytes())
    if (data['kernel'] != standalone.KERNEL or data['plan'] != PLAN
            or data['receivers'] != [0, 319] or list(data['manifests']) != list(KEYS)):
        raise ValueError('changed panel')
    return data['manifests']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    expected = pins()
    with ProcessPoolExecutor(args.workers) as pool:
        for key, got in pool.map(generate, [(args.root, args.ldc, key) for key in KEYS]):
            if expected[key] != got:
                raise ValueError(f'replay mismatch at {key}')
    print(f'{len(expected)} paired settlements match')
