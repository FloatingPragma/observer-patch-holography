"""A local three-valued response computed from the actual Level 202 contacts."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "energy/recoil"))
import sphere as physical

BLOCK = 4**10
ADDRESS = 15
SIZE = 9


def home(x, y):
    """Address of the down triangle with lower corner (x,y) in the depth-ten tile."""
    vertices = [(x + 1, y), (x + 1, y + 1), (x, y + 1)]
    # Use the centroid, in integer thirds of the small lattice edges.
    px, py = (sum(c) for c in zip(*vertices))
    # Coordinates along the two oriented edges at the first parent vertex.
    width = 3 * 2**10
    out = 0
    for _ in range(10):
        width //= 2
        a, b, c = 2 * width - px - py, px, py
        assert min(a, b, c) > 0
        if a > width:
            child = 0
        elif b > width:
            child = 1
            px, py = c, a
        elif c > width:
            child = 2
            px, py = a, b
        else:
            child = 3
            px, py = width - a, width - b
        out = 4 * out + child
    return out


def pattern():
    # Expand (1+X+Y)^8 over Z/3.
    polynomial = {(0, 0): 1}
    for _ in range(SIZE - 1):
        nxt = Counter()
        for (x, y), value in polynomial.items():
            for point in ((x, y), (x + 1, y), (x, y + 1)):
                nxt[point] += value
        polynomial = {p: v % 3 for p, v in nxt.items() if v % 3}
    return {home(217 + x, 511 + y): v for (x, y), v in polynomial.items()}


def geometry(block=ADDRESS, lane=0):
    q = {2 * (block * BLOCK + x) + lane: v for x, v in pattern().items()}
    assert all(not physical.drain(u // 2) for u in q)
    rim = {v for u in q for v in physical.chart(u)}
    outlets = {v for v in rim if physical.drain(v // 2)}
    sites = set(q) | (rim - outlets)
    assert all(u // 2 // BLOCK == block for u in sites | outlets)
    assert len(q) == 36 and len(outlets) == 3
    assert all(sum(q.get(v, 0) for v in physical.chart(u)) % 3 == 0 for u in sites)
    return q, sites, outlets


def verify_translation():
    q, sites, outlets = geometry()
    second, observers, holes = geometry(ADDRESS + 257)
    step = 2 * 257 * BLOCK
    assert second == {u + step: x for u, x in q.items()}
    assert observers == {u + step for u in sites} and holes == {
        u + step for u in outlets
    }
    for u in sites:
        assert physical.chart(u + step) == tuple(v + step for v in physical.chart(u))
    # Exchanging both register lanes implements a second independent meter.
    mirror, other, drains = geometry(lane=1)
    assert mirror == {u + 1: x for u, x in q.items()}
    assert other == {u ^ 1 for u in sites} and drains == {u ^ 1 for u in outlets}


if __name__ == "__main__":
    verify_translation()
    print("Two disjoint physical tiles and the opposite register lane agree.")
