"""Identify the physical Level 202 sides of the compact indices used in two fixtures."""

from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sphere202 import opposite_side, LEVEL
from engine import prepare
from screen import FACES

M = prepare(LEVEL, 1, seed=1499, stock=1)


def address(u):
    return int(M.names[u // 2]), u % 2


@cache
def vertices(home):
    """Exact dyadic corner labels in the root icosahedron, used without a metric."""
    root, suffix = divmod(home, 4**LEVEL)
    corners = [
        tuple(1 << LEVEL if j == v else 0 for j in range(12)) for v in FACES[root]
    ]
    for rank in reversed(range(LEVEL)):
        child = (suffix >> (2 * rank)) & 3
        mid = [
            tuple((a + b) // 2 for a, b in zip(corners[j], corners[(j + 1) % 3]))
            for j in range(3)
        ]
        assert all(
            2 * c == a + b
            for j in range(3)
            for c, a, b in zip(mid[j], corners[j], corners[(j + 1) % 3])
        )
        corners = (
            mid if child == 3 else [corners[child], mid[child], mid[(child - 1) % 3]]
        )
    return corners


@cache
def links(u):
    if u >= M.sink or address(u)[0] % 257 == 139 or not M.active[u]:
        return ()
    row = tuple(map(int, M.near[u]))
    h, lane = address(u)
    for k, v in enumerate(row):
        if v >= M.sink or address(v)[0] % 257 == 139:
            return ()
        other, back = opposite_side(LEVEL, h, k)
        if address(v) != (other, 1 - lane):
            return ()
        x, y = vertices(h), vertices(other)
        assert x[k] == y[(back + 1) % 3] and x[(k + 1) % 3] == y[back]
    return row
