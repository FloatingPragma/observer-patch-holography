"""Freeze the matched appointment using the ordinary round alone."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

import numpy as np

from ...chime import sphere
from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split

HERE = Path(__file__).parent
KEYS = [f'L2-{5106093+1000*i}' for i in range(96)]


def choose(info):
    initial = info['initial_loads']
    if not {0, 2} <= set(initial) or not info['passes']:
        return None
    peers = info['partners']
    words = sphere._codes(info).reshape(len(peers), -1, 3)[:, 0, 1:].astype(int)
    ask = (words//27 != words//3 % 3).any(axis=1)
    pairs = []
    for a, (b, c, d) in enumerate(peers):
        if peers[b][0] != a or initial[a] != 1 or initial[b] != 1:
            continue
        if ask[a] and ask[b]:
            pairs.append((initial[c] != 1 or initial[d] != 1, a, b))
    return min(pairs) if pairs else None


def read(base, key, pins=None):
    if pins is None:
        pins = {arm: booking.digest(base/arm/'manifest.json') for arm in fresh.ARMS}
    item, = split.deliveries(base, keys=[key], manifests=pins)
    return item[1:], pins


def generate(root, ldc, workers):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(i):
        key = KEYS[i]
        target = root/key
        target.mkdir()
        cmd = ['node', HERE.resolve()/'prepare.mjs', ldc.resolve(), KERNEL, str(i)]
        subprocess.run(cmd, check=True, cwd=target)
        (info, *_), pins = read(target/'11', key)
        pair = choose(info)
        manifests = {'11': pins}
        if pair:
            subprocess.run([*cmd, *map(str, pair[1:])], check=True, cwd=target)
            for name in ('02', '20', 'test'):
                _, manifests[name] = read(target/name, key)
        return key, manifests

    with ThreadPoolExecutor(max_workers=workers) as pool:
        book = dict(pool.map(simulate, range(len(KEYS))))
    (root/'panel.json').write_bytes((json.dumps(book, indent=2)+'\n').encode())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    generate(args.root, args.ldc, args.workers)
