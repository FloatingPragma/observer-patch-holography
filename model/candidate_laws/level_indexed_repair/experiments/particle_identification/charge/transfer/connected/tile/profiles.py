"""Compute the two ternary meters on one sheet of a whole Level 202 tile."""

from collections import Counter
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[7] / "experiments/mamenas_visser_formation"))
from reader import peer  # noqa: E402

LEVEL, PREFIX, DEPTH = 202, 227, 9
W = 1 << DEPTH


def hole(h):
    # In this range no placement-one protected home can occur.
    assert 3 < h < 4**LEVEL // 2**53
    return h % 257 == 139


def contacts(u):
    h, lane = divmod(u, 2)
    out = []
    for side in range(3):
        v, back = peer({}, LEVEL, h, side)
        assert peer({}, LEVEL, v, back) == (h, side)
        out.append(2 * v + 1 - lane)
    return tuple(out)


def tile():
    """Check the lattice against all physical contacts, including the exterior."""
    up, down = {}, {}

    def visit(n, h, a, b, c):
        if n:
            ab = ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2)
            bc = ((b[0] + c[0]) // 2, (b[1] + c[1]) // 2)
            ca = ((c[0] + a[0]) // 2, (c[1] + a[1]) // 2)
            for j, triple in enumerate(
                ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))
            ):
                visit(n - 1, 4 * h + j, *triple)
            return
        x, y = min(a[0], b[0], c[0]), min(a[1], b[1], c[1])
        d = a[0] + b[0] + c[0] - 3 * x - 1
        assert d in (0, 1)
        (up, down)[d][x, y] = h

    visit(DEPTH, PREFIX, (0, 0), (W, 0), (0, W))
    assert (len(up), len(down)) == (W * (W + 1) // 2, W * (W - 1) // 2)
    a, b = ({p for p, h in t.items() if hole(h)} for t in (up, down))
    extra = set()
    for (x, y), h in up.items():
        edges = {v // 2 for v in contacts(2 * h + 1)}
        assert len(edges) == 3
        outside = []
        for v in ((x, y), (x - 1, y), (x, y - 1)):
            if v in down:
                edges.remove(down[v])
            else:
                outside.append(v)
        assert len(outside) == len(edges)
        assert all(v // (4**DEPTH) != PREFIX for v in edges)
        # At corners neither of the two outer neighbours is a collector.
        for v in edges:
            if hole(v):
                assert len(outside) == 1
                extra.add(outside[0])
    assert (len(a), len(b), len(extra)) == (639, 382, 7)
    return down, a, b, extra


def add(a, b, c, d):
    """Each F3 vector is represented by separate bit masks for +1 and -1."""
    m, n = ~(a | b), ~(c | d)
    return (a & n) | (c & m) | (b & d), (b & n) | (d & m) | (a & c)


def solve(sources, blocked):
    """Find H=(1+X+Y)Q supported on sources, with Q zero on blocked."""
    powers = [(1, 0)]
    for _ in range(2 * W + 2):
        a, b = powers[-1]
        powers.append(add(b, a, b << 1, a << 1))  # (-1-X) to the next power
    left = min(x for x, y in sources)
    bottom = min(y for x, y in sources)
    first = 1 + max(x + y for x, y in sources) - left - bottom
    rows = first + len(blocked)
    basis = {}
    found = []
    for j, (x, y) in enumerate(sources):
        # Coefficients of H(X,-1-X) after removal of common powers.
        a, b = powers[y - bottom]
        a <<= x - left
        b <<= x - left
        # Coefficients of the formal quotient H/(1+X+Y) at forbidden sites.
        for k, (u, v) in enumerate(blocked, first):
            if u >= x and v >= y:
                c, d = powers[u - x + v - y]
                if (c >> (u - x)) & 1:
                    a |= 1 << k
                if (d >> (u - x)) & 1:
                    b |= 1 << k
        # Keep the source combination in the high bits.
        a |= 1 << (rows + j)
        while True:
            pivot = (a | b) & -(a | b)
            if pivot >= 1 << rows:
                h = {
                    v: ((a >> (rows + i)) & 1) - ((b >> (rows + i)) & 1)
                    for i, v in enumerate(sources)
                    if ((a | b) >> (rows + i)) & 1
                }
                found.append(h)
                break
            if pivot not in basis:
                basis[pivot] = (a, b) if a & pivot else (b, a)
                break
            c, d = basis[pivot]
            a, b = add(a, b, d, c) if a & pivot else add(a, b, c, d)
    assert len(basis) + len(found) == len(sources)
    return found


def profiles():
    down, up_holes, down_holes, exterior = tile()
    sources = solve(sorted(up_holes), sorted(down_holes))
    assert [len(h) for h in sources] == [16, 175]
    # An up profile uses the reversed equation, allowing rim collectors too.
    assert not solve(
        sorted((-x, -y) for x, y in down_holes | exterior),
        sorted((-x, -y) for x, y in up_holes),
    )
    modes = []
    for h in sources:
        q = {}
        for x in range(W):
            for y in range(W - x):
                val = (
                    h.get((x, y), 0) - q.get((x - 1, y), 0) - q.get((x, y - 1), 0)
                ) % 3
                if val:
                    assert (x, y) in down and (x, y) not in down_holes
                    q[x, y] = val
        mode = {2 * down[v]: s for v, s in q.items()}
        sums = Counter(
            v for u, s in mode.items() for v in contacts(u) for _ in range(s)
        )
        assert all(hole(v // 2) or t % 3 == 0 for v, t in sums.items())
        modes.append(mode)
    p, q = modes
    assert (len(p), len(q)) == (3990, 20145)
    assert Counter(p.values()) == {1: 1995, 2: 1995}
    assert all((v // 2) // 4**8 == 910 for v in p)
    assert any((v // 2) // 4**8 != 910 for v in q)
    # Pair both integer lifts against each reduced mode.
    gram = [
        [sum(t * b.get(u, 0) for u, t in a.items()) % 3 for b in modes] for a in modes
    ]
    assert gram == [[0, 2], [2, 0]]
    for i, j in product(range(3), repeat=2):
        assert any((i * a + j * b) % 3 for a, b in gram) == bool(i or j)
    charges = {v: (p.get(v, 0), q.get(v, 0)) for v in p.keys() | q.keys()}
    centers = {v for u in charges for v in contacts(u) if not hole(v // 2)}
    stars = Counter()
    for v in centers:
        neighbours = {charges.get(u, (0, 0)) for u in contacts(v)}
        if len(neighbours) == 1:
            stars[neighbours.pop()] += 1
    assert set(stars) == set(product(range(3), repeat=2)) - {(0, 0)}
    print("Down rank 637/639, up rank 389/389. Site counts", len(p), len(q))
    print("Pairings modulo three", gram, "uniform junctions", sum(stars.values()))
    return charges


if __name__ == "__main__":
    assert __debug__
    profiles()
