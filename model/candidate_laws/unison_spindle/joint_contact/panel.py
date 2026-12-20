"""Run a new panel of matched full settlements through the standalone Collider."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from ..paired_signals.standalone import KERNEL

HERE = Path(__file__).parent
ARMS = ('joint', 'spindle', 'loom')
KEYS = {level:[f'L{level}-{7500091+level+1000*i}' for i in range(size)]
        for level, size in [(1, 48), (2, 96)]}


def simulate(dest, ldc, key):
    dest.mkdir(parents=True, exist_ok=False)
    level, seed = key[1:].split('-')
    subprocess.run(['node', HERE.resolve()/'run.mjs', ldc.resolve(), KERNEL, level, seed],
                   check=True, cwd=dest)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for i, done in enumerate(pool.map(lambda key: simulate(args.out/key, args.ldc, key),
                                          KEYS[1]+KEYS[2])):
            if (i+1) % 12 == 0:
                print(i+1, flush=True)
