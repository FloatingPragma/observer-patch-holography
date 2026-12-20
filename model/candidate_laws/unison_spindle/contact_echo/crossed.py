"""Generate and audit the two launches with the same sender and returning contact."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np

from .. import clock_trial, trial_booking as booking
from ..paired_signals import standalone
from ..registration import fresh
from . import routes

HERE = Path(__file__).parent
KEY = 'L2-4286093'
ARMS = fresh.ARMS
PATTERNS = tuple(''.join(p) for p in product('01', repeat=4))
ORIGINAL = '1110'
START = (22, 27)
RELAY = (37, 35)
END = (41, 38)
SITES = ((22, 407), (27, 407), (37, 87), (35, 87))


def generate(root, ldc, workers, *, repeats=None):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(job):
        name, arm = job
        target = root/name/arm
        target.mkdir(parents=True)
        settings = [name] if repeats is None else [repeats[name], name]
        subprocess.run(['node', (HERE/'crossed.mjs').resolve(), ldc.resolve(),
                        standalone.KERNEL, arm, *settings], check=True, cwd=target)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, product(PATTERNS if repeats is None else repeats, ARMS)))


def read(root, pattern, *, repeat=None):
    base = root/(pattern if repeat is None else repeat)
    books = {a:json.loads((base/a/'manifest.json').read_bytes()) for a in ARMS}
    fresh.check(books, [KEY])
    copies = [clock_trial.read(base/a, KEY, books[a][KEY]) for a in ARMS]
    info, tape, signs = copies[0]
    np.testing.assert_array_equal(signs != 0, copies[1][2] != 0)
    if info['passes'] <= max(END):
        raise ValueError('settled before the last return')
    inputs = tape['lo']-tape['hi']
    if ''.join(str(int(inputs[t, e] > 0)) for t, e in SITES) != pattern:
        raise ValueError('wrong opening settings')
    c, words, bits = routes.inputs(info, inputs)
    if (c.order[122] != (6, 7) or c.order[454] != (66, 78)
            or c.distance[7, 78] < 3 or c.index[[122, 454]].tolist() != [407, 87]
            or c.slots[:, 122].tolist() != [0, 0] or c.slots[:, 454].tolist() != [2, 2]):
        raise ValueError('different contacts')
    return words, bits, info, tape


def check_inputs(pattern, words):
    for j in (0, 1):
        x, y = int(pattern[j]), int(pattern[j+2])
        for a, slot, t, expected in ((7, 0, START[j], (2-j, 1+j)),
                                      (78, 2, RELAY[j], (1, 1+x)),
                                      (7, 0, END[j], (1, 1+x*(1-y)))):
            actual = divmod(int(words[a, t, slot])//9, 3)
            if actual != expected:
                raise ValueError(f'wrong input at {a}, report {t}')


def check_first(records):
    """Flip one setting with all three others held fixed."""
    for name in PATTERNS:
        left = records[name]
        for j in range(4):
            if name[j] == '1':
                continue
            right = records[name[:j]+'1'+name[j+1:]]
            if j >= 2 and name[j-2] == '0':
                np.testing.assert_array_equal(left, right)
                continue
            home, first = (78, 3*RELAY[j]+2) if j < 2 else (7, 3*END[j-2])
            steps = min(left.shape[1], right.shape[1])
            changes = np.flatnonzero((left[home, :steps] != right[home, :steps]).ravel())
            if not len(changes) or changes[0] != first:
                raise ValueError(f'wrong first transaction at {home}')


def audit(root, earlier):
    book = json.loads((HERE/'relay.json').read_bytes())
    original = {}
    for arm in ARMS:
        manifest = earlier/'part0'/arm/'manifest.json'
        if booking.digest(manifest) != book['manifests']['part0'][arm]:
            raise ValueError('wrong earlier observations')
        original[arm] = json.loads(manifest.read_bytes())[KEY]['files']
        new = json.loads((root/ORIGINAL/arm/'manifest.json').read_bytes())
        if new[KEY]['files'] != original[arm]:
            raise ValueError('original preparation failed to replay')
    words, refs, counts, transactions = {}, {}, {}, {}
    for name in (ORIGINAL, *(p for p in PATTERNS if p != ORIGINAL)):
        row, bits, info, tape = read(root, name)
        if name == ORIGINAL:
            controls = bits.copy()
            addresses = info['partners']
        if addresses != info['partners']:
            raise ValueError('changed appointment order')
        n = min(len(bits), len(controls))
        expected = controls[:n].copy()
        for i, t in enumerate(START+RELAY):
            expected[t, 122 if i < 2 else 454] = int(name[i])
        np.testing.assert_array_equal(bits[:n], expected)
        check_inputs(name, row)
        words[name] = row
        transactions[name] = info['records_sha256']
        refs[name] = {a:booking.digest(root/name/a/'manifest.json') for a in ARMS}
        counts[name] = len(bits)
    check_first(words)
    return dict(kernel=standalone.KERNEL, receivers=[0, 319], key=KEY, original=original,
                writes=counts, transactions=transactions, manifests=refs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('earlier', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if args.generate:
        generate(args.root, args.generate, args.workers)
    body = json.dumps(audit(args.root, args.earlier), indent=2, allow_nan=False)
    if args.check and json.loads(body) != json.loads((HERE/'crossed.json').read_bytes()):
        raise ValueError('controlled results differ')
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
