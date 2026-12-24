"""An ordinary settled sphere with a clock on a regular disk."""

from itertools import product
import numpy as np
from ..hinge.packet_clock.field import unfold, align
from .agreement import switched


def u(x, y):
    a, b = x // 2, y // 2
    j = 20721 // (12 ** (2 * (x % 2) + y % 2)) % 12
    f = (a, b, a + b)[j // 4]
    return (-1) ** ((a + b + (f + j % 4) // 2) % 2)


def v(x, y):
    return u(x, y) + u(x - 1, y) + (-1) ** (x % 2) * u(x, y - 1)


def verify():
    for x, y in product(range(8), repeat=2):
        if abs(v(x, y)) != 1 or v(x, y) + v(x + 1, y) + (-1) ** (x % 2) * v(
            x, y + 1
        ) != u(x, y):
            raise ValueError("Invalid clock pattern")


def prepare(s, first, centre, radius, turn=0, distance=None, all_paths=False):
    verify()
    chart = unfold(s, centre, radius, origin=(0, 0, 0, turn))
    if distance is None:
        distance = radius
    signs = -np.sign(first[:, 0, :]).astype(np.int8)
    frame, conflicts = align(s, chart, signs)
    if conflicts:
        raise ValueError("Pilot signs fail the regular chart")
    flip = []
    paths = {centre: [centre]}
    for i, (x, y, side, _, d) in chart.items():
        sign = (v if side else u)(int(x), int(y))
        if sign * frame[i] < 0:
            flip.append(int(i))
        if d:
            parents = [
                paths[j] for j in s.across[i] if j in paths and chart[j][-1] == d - 1
            ]
            paths[i] = parents[0] + [int(i)] if len(parents) == 1 and parents[0] else []
    opening = switched(s, signs, flip)
    first_sign = -opening[centre]
    if abs(sum(first_sign)) != 1:
        raise ValueError("Wrong centre calibration")
    allowed = set(s.across[centre][first_sign == sum(first_sign)])
    if all_paths:
        return opening, [
            paths[i] for i in sorted(paths) if len(paths[i]) == distance + 1
        ]
    candidates = [
        int(i)
        for i, path in paths.items()
        if len(path) == distance + 1 and path[1] in allowed
    ]
    if len(candidates) != 4:
        raise ValueError("Unexpected path ambiguity")
    source = max(candidates) if turn else min(candidates)
    return opening, paths[source]
