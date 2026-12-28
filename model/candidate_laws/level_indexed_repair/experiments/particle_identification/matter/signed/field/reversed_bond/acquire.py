"""Opposite signed transverse payments before a single tracked native release."""

import argparse
from dataclasses import replace
import gzip
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "energy/recoil"))
import sphere

sys.path.insert(0, str(HERE.parents[4] / "collective_current/signed_source/two_turns"))
import acquire as turns

L, R = 33358346, 33358363
P = (33358437, 33358366)
W = (33358351, 33358356)
PATH = (
    33358351,
    33358344,
    33358433,
    33358438,
    33358435,
    33358456,
    33358463,
    33358460,
    33358451,
    33358356,
)
M = 33358435
FIELDS = ("LtoR", "RtoL", "zero", "shamL", "shamR")


def opening(width, priority, seen, mode):
    seen = set(seen)
    for _ in range(width):
        seen.update(v for u in tuple(seen) for v in sphere.chart(u))
    bare = sphere.native_map(seen)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(bare.names) for lane in (0, 1)
    }
    hand = bare.hand.copy()
    stock = np.zeros_like(bare.stock)
    edges = {L: R, R: L, P[0]: L, P[1]: R, M: PATH[3]}
    for seq in (PATH[:5], PATH[:3:-1]):
        edges.update(zip(seq, seq[1:]))
    for u, v in edges.items():
        i = ids[u]
        k = sphere.chart(u).index(v)
        hand[i] = k
        assert bare.near[i, k] == ids[v]
        stock[i] = int(u not in (L, R, M))
    if mode.startswith("sham"):
        i = ids[L if mode == "shamL" else R]
        hand[i] = (hand[i] + 1) % 3
    order = bare.priority.copy()
    if priority == 0:
        order = np.sort(bare.near, axis=1)
        order[order == bare.sink] = -1
    return replace(bare, stock=stock, hand=hand, priority=order), ids


def run(width):
    rosters = [{}, {}]
    rows = []
    for priority, mode in itertools.product(range(2), FIELDS):
        roster = rosters[priority]
        mesh, ids = opening(width, priority, (*P, L, R, *PATH), mode)
        for src, tag in itertools.product(P, (0, 1)):
            mask = mesh.mask.copy()
            mask[ids[src]] = tag
            init = sphere.Settlement(replace(mesh, mask=mask)).advance()
            funding = [L, L] if mode == "LtoR" else [R, R] if mode == "RtoL" else [L, R]
            steady, prep = turns.stage(init, ids, funding, roster)
            bank, release = turns.stage(steady, ids, [src], roster)
            _, task = turns.stage(bank, ids, [M], roster)
            empty, first = turns.stage(steady, ids, [M], roster)
            _, second = turns.stage(empty, ids, [M], roster)
            stopped, first_leg = turns.stage(init, ids, [src], roster)
            late, second_leg = turns.stage(stopped, ids, funding, roster)
            _, late_task = turns.stage(late, ids, [M], roster)
            rows.append(
                dict(
                    delayed=[first_leg, second_leg],
                    lateTask=late_task,
                    mode=mode,
                    priority=priority,
                    src=src,
                    tag=tag,
                    prepare=prep,
                    release=release,
                    task=task,
                    blank=[first, second],
                )
            )
    return dict(rows=rows, rosters=rosters)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    a = run(5)
    assert a == run(9)
    raw = json.dumps(a, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if opts.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("40 exposures match at both collars.")
