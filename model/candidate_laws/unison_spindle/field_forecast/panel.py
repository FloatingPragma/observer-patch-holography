"""Settle and verify the reserved preparations with both standalone kernels."""

import argparse
from pathlib import Path

from ..registration import fresh

KEYS = [f'L2-{seed}' for seed in range(2274093, 2658093, 1000)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    fresh.generate(args.root, args.ldc, KEYS)
