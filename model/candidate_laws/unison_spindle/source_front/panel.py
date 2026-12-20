"""Obtain new ordinary deliveries and the simultaneous opposite opening."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..balanced_source.panel import KERNEL, read
from ..surface_memory import returns

KEYS = [f'L2-{5202093+1000*i}' for i in range(128)]
HERE = Path(__file__).parent


def select(grid, geometry, first):
    """The even total is known before comparing the two readings."""
    if first.shape != (grid.n, 3):
        raise ValueError('only the first report')
    left = first[grid.pair[:, 0], grid.slot[:, 0]].astype(int)
    even = (left//27+left//9 % 3) % 2 == 0
    region = (geometry.distance[0] <= 4)
    return np.flatnonzero(even & ((geometry.incidence@region) == 2))


def generate(root, ldc, workers):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(key):
        def run(name, ids=()):
            path = root/key/name
            path.mkdir(parents=True)
            cmd = ['node', HERE.resolve()/'launch.mjs', ldc.resolve(), KERNEL, key]
            subprocess.run([*cmd, *map(str, ids)], cwd=path, check=True)
            return read(path, key)

        (info, *_), pins = run('ordinary')
        manifests = dict(ordinary=pins)
        if info['passes']:
            ids = select(reader.layout(info), returns.chart(info), sphere._codes(info)[:, :3])
            if len(ids):
                (other, *_), manifests['reverse'] = run('reverse', ids)
                if info != other:
                    raise ValueError(f'changed transaction history at {key}')
        return key, manifests

    with ThreadPoolExecutor(max_workers=workers) as pool:
        book = dict(pool.map(simulate, KEYS))
    (root/'panel.json').write_bytes((json.dumps(book, indent=2)+'\n').encode())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    generate(args.root, args.ldc, args.workers)
