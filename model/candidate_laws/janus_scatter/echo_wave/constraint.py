"""Identify the allowed actions with just the incoming and outgoing sharp signs."""
import json
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .detector import opposite, unpack, verdict
from .panel import REFERENCE_COUNT, REFERENCE_START
from .reader import paired_blocks


def sharp(x, y):
    """Count support failures and infer the action where the three outputs differ."""
    if (x.ndim != 2 or x.shape != y.shape or x.shape[1] != 3
            or not np.isin(x, (-1, 1)).all() or not np.isin(y, (-1, 1)).all()):
        raise ValueError("Require triples of signs")
    total = x.sum(axis=1, keepdims=True)
    uniform = np.abs(total[:, 0]) == 3
    split = uniform & (np.abs(y.sum(axis=1)) != 3)
    missed = ((x == -total) & (y != total)).any(axis=1)
    reverse = (y == -x).all(axis=1)
    left = (y == np.roll(x, 1, axis=1)).all(axis=1)
    right = (y == np.roll(x, -1, axis=1)).all(axis=1)
    return np.array([uniform.sum(), split.sum(), missed.sum(),
                     (uniform & reverse).sum(), (~uniform & reverse).sum(),
                     (~uniform & left).sum(), (~uniform & right).sum(),
                     (~(reverse | left | right)).sum()])


def replay(directory):
    edge = opposite(contacts(80))
    totals = np.zeros((2, 8), dtype=np.int64)
    for block in paired_blocks(directory, REFERENCE_START, REFERENCE_COUNT, 80, 102, False):
        for j in (0, 1):
            pages = unpack(block["words"][:, j], edge)
            x = verdict(pages[:, :, 0]).reshape(-1, 3)
            y = verdict(pages[:, edge, 3]).reshape(-1, 3)
            totals[j] += sharp(x, y)
    return totals.tolist()


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1]))))
