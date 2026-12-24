"""How much of a shared record identifies its home, settlement and local offset?"""

import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import memory
from ...unison_weave.continuity import endpoints
from ..registration import split
from . import common

POSITIONS = 512


def local(info, tape):
    """Orient the opening comparisons locally and order them by appointment."""
    if np.any(tape['lo'] == tape['hi']):
        raise ValueError('tied input')
    slots, side = endpoints(info)
    contrasts = tape['lo']-tape['hi']
    ordered = contrasts[:, slots]*side > 0
    code = (ordered@np.array([4, 2, 1])).T
    # Check independently using the three entries of each delivered home
    # packet in its native side order. The recipient can make this check.
    native = memory.chart(info)[2]
    for home, peers in enumerate(info['neighbors']):
        test = np.zeros(len(contrasts), int)
        for neighbor in info['partners'][home]:
            k = native[home, peers.index(neighbor)]
            a, b = tape['lo'][:, k], tape['hi'][:, k]
            test = 2*test + ((a > b) if home < neighbor else (b > a))
        np.testing.assert_array_equal(test, code[home])
    return code


def words(data, width, positions):
    """Each entry is a full window starting in the permitted range. No padding."""
    if not 0 < width <= 21 or data.ndim != 2 or not np.isin(data, range(8)).all():
        raise ValueError('need one to 21 reports of three bits each')
    n = min(positions, max(0, data.shape[1]-width+1))
    values = np.zeros((len(data), n), np.int64)
    for k in range(width):
        values = 8*values+data[:, k:k+n]
    return values.ravel()


def count(records, width, positions):
    blocks = [words(v, width, positions) for v in records]
    _, sizes = np.unique(np.concatenate(blocks), return_counts=True)
    total = int(sizes.sum())
    ambiguous = int(sizes[sizes > 1].sum())
    pairs = int((sizes@(sizes-1))//2)
    limit = sum(map(len, records))*positions
    return dict(width=width, windows=total, short_starts=sum(not len(v) for v in blocks),
                unique=total-ambiguous, tied=ambiguous, pairs=pairs,
                risk_bound=min(1., (limit*(limit-1)//2)*2.**(-3*width)))


def survey(root):
    deliveries = split.deliveries(root, keys=common.KEYS, manifests=common.MANIFESTS)
    records = [local(info, tape) for _, info, tape, _, _ in deliveries]
    return dict(manifests=common.MANIFESTS, reports=[v.shape[1] for v in records],
                positions=POSITIONS, prefixes=[count(records, w, 1) for w in (8, 12)],
                unrestricted=[count(records, w, POSITIONS) for w in (8, 12, 14, 18)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shared', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.write_bytes((json.dumps(survey(args.shared), indent=2, allow_nan=False)+'\n').encode())
