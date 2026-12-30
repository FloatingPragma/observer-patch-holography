"""Lay fixed guides on the physical graph using only the cyclic order of contacts."""

from collections import deque

# Local addresses for a strip of hexagons. No lengths from this chart enter
# the service or the readout. The physical contacts are checked at each mount.
HEX = ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1))
FEED = (
    [(11,-1),(10,-2),(8,-2),(7,-1),(8,0),(7,1),(5,1),(4,0),(2,0)],
    [(13,1),(14,2),(13,3),(11,3),(10,4),(8,4),(7,3),(5,3),(4,2),(2,2),(1,1)],
)
FAST = {
    13: [(-2,0),(-4,0),(-5,-1),(-4,-2),(-2,-2),(-1,-3),(-2,-4),(-4,-4),
         (-5,-3),(-7,-3),(-8,-2),(-7,-1),(-8,0),(-10,0)],
    15: [(-2,0),(-4,0),(-5,-1),(-4,-2),(-2,-2),(-1,-3),(-2,-4),(-4,-4),
         (-5,-5),(-7,-5),(-8,-4),(-7,-3),(-8,-2),(-7,-1),(-8,0),(-10,0)],
}
SLOW = {
    11: [(-1,1),(-2,2),(-1,3),(-2,4),(-4,4),(-5,5),(-7,5),(-8,4),(-7,3),(-8,2),
         (-10,2),(-11,1)],
    13: [(-1,1),(-2,2),(-1,3),(-2,4),(-1,5),(-2,6),(-4,6),(-5,5),(-7,5),
         (-8,4),(-7,3),(-8,2),(-10,2),(-11,1)],
}
LENGTHS = {"I": (13, 13), "X": (15, 11), "T": (13, 11)}


def shift(points, x):
    return [(u+x, v) for u, v in points]


def around(p):
    x, y = p
    assert x % 3
    return [(x+u, y+v) for u, v in reversed(HEX[0 if x % 3 == 2 else 1::2])]


def pattern(n):
    source = shift(HEX[2:]+HEX[:2], 12)
    cells = [shift(HEX, -12*k) for k in range(n)]
    ends = shift([(-4, 0), (-2, 2)], -12*(n-1))
    paths = [*FEED, *(shift(row, -12*k) for k in range(n-1)
                      for row in (*FAST.values(), *SLOW.values()))]
    points = set(source+sum(cells, [])+ends+sum(paths, []))
    for cycle in [source, *cells]:
        for i, p in enumerate(cycle):
            row = around(p)
            assert row[(row.index(cycle[i-1])+1) % 3] == cycle[(i+1) % 6]
    for path in paths:
        assert all(q in around(p) for p, q in zip(path, path[1:]))
    return points, source, cells, ends


def mount(n, near, home, turn):
    points, source, cells, ends = pattern(n)
    return embed(points, source[2], near, home, turn)


def embed(points, start, near, home, turn):
    assert home % 2 == 0
    labels = {start: home}
    turns = {start: turn}
    queue = deque([start])
    while queue:
        p = queue.popleft()
        u = labels[p]
        row = near(u)
        for i, q in enumerate(around(p)):
            if q not in points:
                continue
            v = row[(i+turns[p]) % 3]
            if v is None or u not in near(v):
                return
            t = (near(v).index(u)-around(q).index(p)) % 3
            if q in labels:
                if labels[q] != v or turns[q] != t:
                    return
            else:
                labels[q], turns[q] = v, t
                queue.append(q)
    if len(set(labels.values())) != len(points):
        return
    assert set(labels) == points
    return labels


def wire(labels, word, delays):
    _, source, cells, ends = pattern(len(word)+1)
    hands = {}
    paths = list(FEED)
    for k, c in enumerate(word):
        a, b = LENGTHS[c]
        paths.extend((shift(FAST[a], -12*k), shift(SLOW[b], -12*k)))
    for path in paths:
        for p, q in zip(path[1:-1], path[2:]):
            assert p not in hands
            hands[p] = q
    opening = (0, 0, 1 if delays[0] else 2, 0, 0, 1 if delays[1] else 2)
    for cycle, orders in [(source, opening)]+[(r, (0,1,1,2,0,0)) for r in cells]:
        for i, p in enumerate(cycle):
            assert p not in hands
            row = around(p)
            hands[p] = row[(row.index(cycle[i-1])+orders[i]) % 3]
    assert set(ends).isdisjoint(hands)
    assert all(q in hands or q in ends for q in hands.values())
    return ({labels[p]: labels[q] for p, q in hands.items()},
            [labels[p] for p in (source[2], source[5])],
            [labels[r[3]] for r in cells], [labels[p] for p in ends])
