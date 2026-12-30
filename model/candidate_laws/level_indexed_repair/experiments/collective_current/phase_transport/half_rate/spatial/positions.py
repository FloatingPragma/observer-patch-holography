"""Enroll three translated orbit centres and their shortest physical contact paths."""

from collections import deque
from itertools import product
from pathlib import Path
from runpy import run_path

RIG = run_path(str(Path(__file__).resolve().parents[1] / "apparatus.py"))
LAB = RIG["LAB"]

CENTRES = (-3, 0, 3)
SETTINGS = [
    *product((0, 4), repeat=3),
    (None, None, None),
    (0, None, None),
    (None, 0, None),
    (None, None, 0),
]


def layout(level, rotation):
    disc, xy, offsets = LAB["chart"](level, rotation)
    at = {v: k for k, v in xy.items()}
    orbits = [[at[(a + x, b)] for a, b in RIG["ORBIT"]] for x in CENTRES]
    assert len(set().union(*orbits)) == 21
    motors = [at[(x + 1, 0)] for x in CENTRES]
    assert not set(motors) & set().union(*orbits)
    receivers = [line[0] for line in orbits]

    def path(src, dst):
        queue = deque([src])
        prev = {src: None}
        while dst not in prev:
            u = queue.popleft()
            for v in sorted(
                LAB["discs"]["near"](u), key=lambda h: xy.get(h, (999, 999))
            ):
                if v in xy and v not in prev:
                    prev[v] = u
                    queue.append(v)
        route = [dst]
        while route[-1] != src:
            route.append(prev[route[-1]])
        return list(reversed(route))

    ruler = [path(a, b) for a, b in zip(receivers, receivers[1:])]
    assert [len(p) - 1 for p in ruler] == [4, 4]
    return disc, xy, offsets, orbits, motors, ruler
