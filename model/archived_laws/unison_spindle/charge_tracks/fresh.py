"""Independent paired Collider follow-up to the fifth-close cohort."""
import argparse
from pathlib import Path

from ..registration import fresh

KEYS = [f'L2-{seed}' for seed in range(1218093, 1282093, 1000)]
BLIND = [f'L2-{seed}' for seed in range(1282093, 1378093, 1000)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--blind', action='store_true')
    args = parser.parse_args()
    fresh.generate(args.root, args.ldc, BLIND if args.blind else KEYS)
