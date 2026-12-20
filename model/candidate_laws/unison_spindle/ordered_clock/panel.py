"""Fresh copies of the crossed-contact experiment plus the stopped control."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from ..paired_signals.standalone import KERNEL

HERE = Path(__file__).parent
FRESH = range(192, 288)
CONTROL = range(192, 240)


def generate(root, ldc, workers):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(i):
        base = root/f'hand-{i}'
        base.mkdir()
        subprocess.run(['node', HERE.resolve()/'settle.mjs', ldc.resolve(), KERNEL, str(i)],
                       cwd=base, check=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, FRESH))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    generate(args.root, args.ldc, args.workers)
