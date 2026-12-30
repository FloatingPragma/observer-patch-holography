"""Embed the published 1477 seed inside an address-keyed physical radius-150 collar."""

from collections import deque
from dataclasses import replace
from functools import cache
from hashlib import blake2b
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "capture.py"))
REF = L["BASE"]["prepare"]
G = run_path(str(L["PI"] / "levels.py"))
sys.setrecursionlimit(10000)


@cache
def peers(h):
    return tuple(G["door"](202, 2 * h, k)[0] // 2 for k in range(3))


def opening(radius):
    small = REF(202, seed=1477)
    if radius == 50:
        return small
    assert radius == 150
    dist = {0: 0}
    queue = deque([0])
    while queue:
        h = queue.popleft()
        if dist[h] < radius:
            for v in peers(h):
                if v not in dist:
                    dist[v] = dist[h] + 1
                    queue.append(v)
    inner = set(small.names)
    assert inner == {h for h, d in dist.items() if d <= 50}
    names = small.names + sorted(set(dist) - inner)
    pos = {h: i for i, h in enumerate(names)}
    sink = 2 * len(names)
    active = np.r_[np.repeat([h % 257 != 139 for h in names], 2), False]
    active[: small.sink] = small.active[: small.sink]
    near = np.full((sink + 1, 3), sink, np.int32)
    hand = np.zeros(sink + 1, np.int32)
    mask = np.zeros(sink + 1, np.uint8)
    mask[: small.sink] = small.mask[: small.sink]
    hand[: small.sink] = small.hand[: small.sink]
    for i, h in enumerate(names):
        for k, v in enumerate(peers(h)):
            if v in pos:
                near[2 * i, k], near[2 * i + 1, k] = 2 * pos[v] + 1, 2 * pos[v]
        if h not in inner:
            for lane in (0, 1):
                key = f"1477/{h}/{lane}".encode()
                hand[2 * i + lane] = (
                    int.from_bytes(blake2b(key, digest_size=8).digest(), "little") % 3
                )
    near[~active[near]] = sink
    inc = np.sort(near, axis=1)
    inc[~active] = -1
    inc[inc == sink] = -1
    return replace(
        small,
        names=names,
        near=near,
        priority=inc,
        stock=np.where(active, 4, 0).astype(np.int32),
        hand=hand,
        mask=mask,
        active=active,
        sink=sink,
    )
