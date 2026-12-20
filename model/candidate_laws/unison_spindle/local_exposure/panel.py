"""Run, replay and bind complete settlements at the two receivers."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import clock_trial
from ..paired_signals import standalone
from ..registration import fresh

HERE = Path(__file__).parent
KEYS = tuple(f'L2-{18300093+1000*i}' for i in range(128))
REPEATS = tuple(f'L2-{18500093+1000*i}' for i in range(96))
REPEAT_PLAN = '07a34b49481ae06a2b8f06ae5e61510b0ed99a8da9adba77d3dd4042ded0b906'
PLAN = '001ec07de4cff615ab3568dbea803975eaee1978f833882df4713ac8053db5d0'


def dump(result, depth=0):
    """Keep individual readings together in a diff of the evidence files."""
    if not isinstance(result, dict):
        return json.dumps(result, allow_nan=False)
    if not any(isinstance(v, dict) for v in result.values()):
        row = json.dumps(result, allow_nan=False)
        if len(row) <= 180:
            return row
    padding = '  '*depth
    rows = [padding+'  '+json.dumps(k)+': '+dump(v, depth+1) for k, v in result.items()]
    return '{\n'+',\n'.join(rows)+'\n'+padding+'}'


def digest(record):
    """Cover both sets of receipts and the individual file digests across hosts."""
    return sha256(json.dumps(record, sort_keys=True, separators=(',', ':'),
                             allow_nan=False).encode()).hexdigest()


def read(root, key, expected=None, *, repeat=False):
    """Check all six files, seals and both copies of each measured sign."""
    folder = root/key
    entry = json.loads((folder/'manifest.json').read_bytes())
    proof = digest(entry)
    if expected is not None and proof != expected:
        raise ValueError(f'changed manifest for {key}')
    design = REPEAT_PLAN if repeat else PLAN
    if entry['key'] != key or entry['ldc'] != standalone.KERNEL or entry['plan'] != design:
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


def generate(job, *, repeat=False):
    """A completed measurement is a checkpoint. Verify it before reusing it."""
    root, ldc, key = job
    folder = root/key
    folder.mkdir(exist_ok=True, parents=True)
    file = folder/'manifest.json'
    if not file.exists():
        entry = dict(key=key, ldc=standalone.KERNEL, plan=REPEAT_PLAN if repeat else PLAN)
        for arm in fresh.ARMS:
            dest = folder/arm
            if not (dest/'records'/key).exists():
                standalone.run(dest, ldc, [key], arm=arm)
            entry[arm] = fresh.deposit(dest, arm, ldc, [key])[key]
        fresh.check({a: {key: entry[a]} for a in fresh.ARMS}, [key])
        file.write_text(json.dumps(entry, indent=2), encoding='utf-8')
    return key, read(root, key, repeat=repeat)[0]


def verify_plan(repeat=False):
    text = (HERE/('REPEATS.md' if repeat else 'PLAN.md')).read_text(encoding='utf-8')
    if sha256(text.encode()).hexdigest() != (REPEAT_PLAN if repeat else PLAN):
        raise ValueError('changed local design')


def pins(repeat=False):
    verify_plan(repeat)
    data = json.loads((HERE/('repeats.json' if repeat else 'panel.json')).read_bytes())
    keys, plan = (REPEATS, REPEAT_PLAN) if repeat else (KEYS, PLAN)
    if (data['kernel'] != standalone.KERNEL or data['plan'] != plan
            or data['receivers'] != [0, 319] or list(data['manifests']) != list(keys)):
        raise ValueError('changed panel')
    return data['manifests']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--repeat', action='store_true', help='use the separate repeat panel')
    args = parser.parse_args()
    expected = pins(args.repeat)
    runner = partial(generate, repeat=args.repeat)
    with ProcessPoolExecutor(args.workers) as pool:
        for key, got in pool.map(runner, [(args.root, args.ldc, key) for key in expected]):
            if expected[key] != got:
                raise ValueError(f'replay mismatch at {key}')
    print(f'{len(expected)} paired settlements match')
