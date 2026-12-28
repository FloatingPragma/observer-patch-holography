"""Acquire the complete-sphere finite prefix using the public ordinary service kernel."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from patch_addresses import M, address, links
from engine import Settlement

SHORT = ([11, 24, 43, 64, 93], [11, 22, 41, 64, 93], [163, 202, 161, 122, 93])
BYPASS = (
    [24, 13, 26, 45, 66, 43],
    [22, 39, 60, 89, 62, 41],
    [202, 251, 302, 253, 204, 161],
)
EXIT = [93, 126, 165, 208, 257, 310, 369, 428, 365, 424, 361]
SITES = sorted(set().union(*SHORT, *BYPASS, EXIT))


def base(priority_reverse):
    priority = M.priority.copy()
    for u in SITES:
        neighbors = links(u)
        assert len(neighbors) == 3 and M.mask[u] == 0
        priority[u] = sorted(neighbors, key=address, reverse=priority_reverse)
    return replace(M, priority=priority)


def seat_detectors(mesh):
    # The public kernel uses slot zero for Ada. Exchange triangle names and
    # arrays together so Ada sits at 126 and Bea at physical 93.
    perm = np.arange(mesh.sink + 1, dtype=np.int32)
    perm[[0, 1, 126, 127]] = [126, 127, 0, 1]
    names = mesh.names.copy()
    names[0], names[63] = names[63], names[0]
    priority = mesh.priority[perm]
    return replace(
        mesh,
        names=names,
        near=perm[mesh.near[perm]],
        priority=np.where(priority < 0, -1, perm[priority]),
        sources=perm[mesh.sources].tolist(),
        bea=93,
        active=mesh.active[perm],
        stock=mesh.stock[perm],
        hand=mesh.hand[perm],
        mask=mesh.mask[perm],
    ), perm


def take(bank, arm, switches, sources, swap=False, blank=False):
    hand = bank.hand.copy()
    stock = bank.stock.copy()
    mask = bank.mask.copy()

    def point(u, v):
        hand[u] = links(u).index(v)

    for short, detour, delay in zip(SHORT, BYPASS, switches):
        for path in (short[1:], detour[1:]):
            for u, v in zip(path, path[1:]):
                point(u, v)
        point(short[1], detour[1] if delay else short[2])
    point(11, SHORT[arm][1])
    point(163, 202)
    for u, v in zip(EXIT, EXIT[1:]):
        point(u, v)

    for u, tag in ((11, 2 if swap else 1), (163, 1 if swap else 2)):
        mask[u] = 0 if blank else tag
        stock[u] += int(u in sources)

    mesh = replace(bank, hand=hand, stock=stock, mask=mask)
    mesh, perm = seat_detectors(mesh)
    trial = Settlement(mesh)
    # The two physical lanes must alternate from the public default.
    # No post-release permission, granting, clock or stopping input affects a transfer.
    while trial.debit[93] < len(sources):
        assert trial.progress[0] < 16
        trial.advance(limit=1)
    books = {}
    for u in np.flatnonzero(trial.debit + trial.credit):
        u = int(u)
        physical = int(perm[u])
        assert physical in SITES
        books[physical] = list(map(int, trial.words(u)))
    return {"words": books, "peerAtFirstReceipt126": int(trial.front[0, 0])}


def experiment():
    for group in SHORT:
        assert all(links(u) for u in group)
    normal, reverse = base(False), base(True)
    trials = {}
    for arm, a, b, q in product(range(2), repeat=4):
        args = arm, (a, b, q)
        for label, bank, sources, swap, blank in (
            ("both", normal, (11, 163), False, False),
            ("signal", normal, (11,), False, False),
            ("reference", normal, (163,), False, False),
            ("swap", normal, (11, 163), True, False),
            ("reverse", reverse, (11, 163), False, False),
            ("blank", normal, (11, 163), False, True),
        ):
            trials[f"{arm}{a}{b}{q}-{label}"] = take(bank, *args, sources, swap, blank)
    collar = sorted(set(SITES).union(*(links(u) for u in SITES)))
    return {
        "addresses": {u: address(u) for u in collar},
        "sites": {u: {"address": address(u), "doors": links(u)} for u in SITES},
        "trials": trials,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(experiment(), separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(target.read_bytes()) == raw
    print("Replayed 96 ordinary native exposures")
