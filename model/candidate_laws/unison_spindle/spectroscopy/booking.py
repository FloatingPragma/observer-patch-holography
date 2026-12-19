"""Independent short-window spectra on paired Spindle and Loom settlements."""
import argparse
from pathlib import Path

from ..registration import fresh

KEYS = [f'L2-{seed}' for seed in range(522093, 570093, 1000)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('ldc', type=Path)
    args = parser.parse_args()
    fresh.generate(args.out, args.ldc, KEYS)
