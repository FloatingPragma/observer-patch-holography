"""Paired, replayed full settlements for the contact return comparison."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ..registration import fresh

GROUPS = {f'part{i}': [f'L2-{3426093+1000*j}' for j in range(192*i, 192*(i+1))]
          for i in range(4)}
RELAYS = {f'part{i}': [f'L2-{4194093+1000*j}' for j in range(192*i, 192*(i+1))]
          for i in range(4)}


def generate(root, ldc, workers, groups=GROUPS):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(name):
        fresh.generate(root/name, ldc, groups[name])

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, groups))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    parser.add_argument('--relay', action='store_true', help='use the later relay assignments')
    generate(args.root, args.ldc, args.workers, RELAYS if args.relay else GROUPS)
