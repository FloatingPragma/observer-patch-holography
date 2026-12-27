"""Replay both collectors on independent identification and forecast panels."""
from functools import partial
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

import numpy as np

from . import early, measure, service
from .. import return_net
from ...janus import network


def readings(book):
    tags = [own[0][3] > 0 for own in book]
    axes = [[network.pole(p[0], p[1]) for p in own[:2]] for own in book]
    return tags, axes


def collect(lines, first, n):
    """Use only the first two answers after verification of the full release."""
    tags, axes = [], []
    digest = sha256()
    for seed, (line, book) in zip(range(first, first+2304), lines, strict=True):
        if json.loads(line)[0] != seed or len(book) != n:
            raise ValueError("Unexpected opening")
        digest.update(line+b"\n")
        bits, directions = readings(book)
        tags.append(bits)
        axes.append(directions)
    return np.array(tags), np.array(axes), digest.hexdigest()


def identify(tags, axes):
    flips = axes[:, :, 1] == np.array(network.opp)[axes[:, :, 0]]
    return early.decode(tags, flips)


def forecast(links, tags, axes):
    """Freeze the senders before scoring the reserved openings."""
    outcomes = []
    for i, j in links:
        counts = [[0]*4, [0]*4]
        for k in np.flatnonzero(tags[:, j]):
            v, w = axes[k, i, 0], axes[k, j, 1]
            score = 3 if v == w else 0 if network.opp[v] == w else (
                2 if network.side(v, w) == 1 else 1)
            counts[int(not tags[k, i])][score] += 1
        outcomes.append([i, j, *counts])
    return outcomes


def start(level):
    return 51200000+level*100000


def trial(level, run):
    n = 20*4**level
    first = start(level)
    tags, axes, train = collect(run(first), first, n)
    rows = identify(tags, axes)
    frozen = early.links(rows)
    tags, axes, test = collect(run(first+2304), first+2304, n)
    result = forecast(frozen, tags, axes)
    # Only here inspect the prepared contacts, including inactive receivers.
    near = network.levels()[level][0].across.tolist()
    actual = [(i, j) for j in range(n) if (i := return_net.route(near, j)) is not None]
    if actual != frozen:
        raise ValueError("Wrong link or missed input")
    return dict(homes=n, first=first, count=2304, identification=train,
                held_out=test, flags=rows, forecast=result)


def replay(root, pool, level):
    def run(first):
        return measure.verified(root, pool, level, first, 2304,
                                partial(service.install, align=True),
                                partial(measure.independent, align=True))
    return trial(level, run)


if __name__ == "__main__":
    with Pool(6) as pool:
        for index in (0, 1):
            print(json.dumps(replay(sys.argv[1], pool, index), separators=(",", ":")), flush=True)
