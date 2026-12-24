"""Reconstruct the Level 2 surface and test both hands from verified settlement panels."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..registration import fresh
from . import analyse, collect, common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path, help='contact settlement root')
    parser.add_argument('second', type=Path, help='relay settlement root')
    parser.add_argument('shared', type=Path, help='root of the common event experiment')
    parser.add_argument('--generate', type=Path, metavar='LDC',
                        help='generate the additional panel with the standalone Collider')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.shared, args.generate, common.KEYS)
    with TemporaryDirectory() as work:
        collect.collect((args.first, args.second), Path(work), args.workers)
        result = analyse.score(Path(work), args.shared)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())


if __name__ == '__main__':
    main()
