"""Physical corner flags and common local receivers on a uniformly refined sphere."""

from collections import deque
from functools import cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import CONFIG, FACES, Opening, Settlement, peer, rotations


@cache
def neighbors(level, home):
    return tuple(peer(CONFIG, level, home, k)[0] for k in range(3))


def working(level, home):
    # A conservative veto even where protection would exempt a home.
    return home % 257 != 139


@cache
def star(level, v):
    flags = {}
    through = {}
    for f, face in enumerate(FACES):
        if v not in face:
            continue
        i = face.index(v)
        w = face[(i + 1) % 3]
        flags[w] = (4 * f + i) * 4 ** (level - 1)
        through[w] = face[(i + 2) % 3]
    cycle = [min(flags)]
    while len(cycle) < 5:
        cycle.append(through[cycle[-1]])
    assert through[cycle[-1]] == cycle[0] and len(set(cycle)) == 5
    ring = [flags[w] for w in cycle]
    outlets = []
    for j, h in enumerate(ring):
        near = set(neighbors(level, h))
        assert near.intersection(ring) == {ring[(j - 1) % 5], ring[(j + 1) % 5]}
        assert working(level, h)
        outlets.append((near - set(ring)).pop())
    return cycle, ring, outlets


@cache
def collector(level, v):
    _, ring, outlets = star(level, v)

    def adjacent(x):
        return [
            2 * h + 1 - x % 2
            for h in neighbors(level, x // 2)
            if h not in ring and working(level, h)
        ]

    live = [o for o in outlets if working(level, o)]
    anchor = 2 * live[0]
    seen = {anchor: 0}
    todo = deque([anchor])
    while todo:
        x = todo.popleft()
        if seen[x] == (30 if level == 202 and v == 4 else 15):
            continue
        for y in adjacent(x):
            if y not in seen:
                seen[y] = seen[x] + 1
                todo.append(y)
    starts = {2 * o + l for o in live for l in (0, 1)}
    assert starts <= set(seen)
    for d in range(4, 12):
        for end in sorted(x for x in seen if seen[x] == d and x not in starts):
            for hub in adjacent(end):
                if hub not in seen or hub in starts:
                    continue
                points = {hub: end}
                todo = deque([hub])
                while todo and not starts <= set(points):
                    x = todo.popleft()
                    for y in adjacent(x):
                        if y in seen and y != end and y not in points:
                            points[y] = x
                            todo.append(y)
                if starts <= set(points):
                    return hub, end, points
    raise AssertionError("No accessible common detector in this collar")
