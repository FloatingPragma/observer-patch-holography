"""Prepare anonymous panels from delivered records. The answer keys stay with the custodian."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ..contact_echo import crossed
from ..registration import split
from . import collect


def schedule(bank):
    rng = np.random.default_rng([5931, bank])
    return (rng.permutation(162), rng.choice([-1, 1], 162),
            rng.permutation(480), rng.choice([-1, 1], 480), rng.permutation(320))


def streams(args):
    bank, root, name, path = args
    groups, filename = collect.PANELS[bank]
    receipt = json.loads((crossed.HERE/filename).read_bytes())
    records = split.deliveries(root/name, keys=groups[name], manifests=receipt['manifests'][name])
    corners, ring, contacts, side, homes = schedule(bank)
    f, q, electric, active, original, past = [], [], [], [], [], []
    for key, info, tape, _, _ in records:
        raw = collect.measurements(info, tape)
        words = sphere._codes(info).reshape(320, -1, 3).astype(int)
        closing = (words[:, :, -1]//3 % 3).T
        before = (words[:, :, 0]//27).T
        if name != 'part3':
            f.append((raw[0][:, contacts]*side).astype(np.int8))
            q.append((closing-before)[:, homes].astype(np.int8))
        else:
            electric.append(raw[2][:, contacts]*side)
            q.append((closing-before[0])[:, homes].astype(np.int8))
            f.append((before-before[0])[:, homes].astype(np.int8))
            x, z = collect.project(*(v[1:] for v in raw), 4)
            _, delayed = collect.project(*(v[:-1] for v in raw), 4)
            active.append(x[:, contacts]*side)
            original.append(z[:, corners]*ring)
            past.append(delayed[:, corners]*ring)
    dest = path/f'addresses-{bank}-{name}.npz'
    if name != 'part3':
        np.savez(dest, flux=np.vstack(f), changes=np.vstack(q))
    else:
        np.savez(dest, charge=np.vstack(q), before=np.vstack(f), closes=np.vstack(electric),
                 measured=np.vstack(active), same=np.vstack(original), earlier=np.vstack(past))
    return str(dest)


def prepare(roots, path, workers):
    jobs = [(b, p, k, path) for b, p in enumerate(roots) for k in collect.PANELS[b][0]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(streams, jobs):
            print(record, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    prepare((args.first, args.second), args.out, args.workers)
