"""Physical collar around the number meters facing the collector at triangle 653."""

from functools import cache
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from sphere202 import LEVEL, Opening, neighbours, opposite_side


@cache
def collar(center, radius):
    distance = {center: 0}
    frontier = {center}
    for k in range(1, radius + 1):
        frontier = {v for h in frontier for v in neighbours(h)} - distance.keys()
        distance.update(dict.fromkeys(frontier, k))
    peer_reader = neighbours(0)[1]
    homes = sorted({0, peer_reader, *distance})
    index = {h: j for j, h in enumerate(homes)}
    sink = 2 * len(homes)
    edges = np.full((sink + 1, 3), sink, dtype=np.int32)
    active = np.zeros(sink + 1, dtype=bool)
    for h in homes:
        if h % 257 == 139:
            continue
        for lane in range(2):
            u = 2 * index[h] + lane
            active[u] = True
            for k, v in enumerate(neighbours(h)):
                far, back = opposite_side(LEVEL, h, k)
                assert far == v and opposite_side(LEVEL, v, back) == (h, k)
                if v in index and v % 257 != 139:
                    edges[u, k] = 2 * index[v] + 1 - lane
    priority = np.sort(edges, axis=1)
    priority[priority == sink] = -1
    mesh = Opening(
        LEVEL,
        1,
        0,
        homes,
        [],
        2 * index[peer_reader] + 1,
        edges,
        sink,
        active.astype(np.int32),
        np.zeros(sink + 1, np.int32),
        active,
        np.zeros(sink + 1, np.uint8),
        priority,
        None,
    )
    return mesh, index, distance
