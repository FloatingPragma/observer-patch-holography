"""Reconstruct the Level 2 surface and test both hands from verified settlement panels."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from . import analyse, collect


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path, help='contact settlement root')
    parser.add_argument('second', type=Path, help='relay settlement root')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        collect.collect((args.first, args.second), Path(work), args.workers)
        result = analyse.score(Path(work))
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())


if __name__ == '__main__':
    main()
