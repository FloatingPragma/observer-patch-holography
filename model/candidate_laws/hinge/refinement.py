"""A matched opening and a two-triplet receiver. See REFINEMENT.md.

The lift is a preparation for a comparison between two separate screens.
The receiver takes no opening, tree, neighbour record or settlement data.
"""

from collections import deque
from typing import NamedTuple

import numpy as np

from . import law
from .run import targets


def _pair_midpoints(old, fine, signs):
    """Reverse interior signs along a pairing of the new corners.

    Each interior edge joins two midpoints. Pair them by paths in a
    spanning tree of that graph, keeping only odd path multiplicities.
    This choice is independent of all the input signs on old sides.
    """
    graph = [[] for _ in range(fine.n_corners)]
    for h in range(3, fine.n_homes, 4):
        for k in range(3):
            x, y = fine.homes[h, k], fine.homes[h, (k + 1) % 3]
            graph[x].append((y, h, k))
            graph[y].append((x, h, k))
    root = old.n_corners
    parent = {root: None}
    order = []
    pending = deque([root])
    while pending:
        x = pending.popleft()
        order.append(x)
        for y, h, k in sorted(graph[x]):
            if y not in parent:
                parent[y] = (x, h, k)
                pending.append(y)
    assert len(order) == old.n_sides
    odd = np.ones(fine.n_corners, dtype=bool)
    for x in order[:0:-1]:
        if odd[x]:
            y, h, k = parent[x]
            odd[y] ^= True
            signs[h, k] *= -1
            signs[fine.across[h, k], fine.back[h, k]] *= -1
    assert not odd[root]


def matched_opening(old, fine, opening, rule="hinge"):
    """Copy both half-sides and prepare only the new corners on target.

    Use standard successive Screen levels and settle each with the same
    old root and default ranks. 'flat' is the six-cell control.
    """
    if fine.level != old.level + 1 or rule not in ("hinge", "flat"):
        raise ValueError("Expected successive levels and the hinge or flat target")
    a = np.asarray(opening)
    if a.shape != old.homes.shape or not np.all((a == 1) | (a == -1)):
        raise ValueError("Expected one sign per directed side")
    if not np.array_equal(a, -a[old.across, old.back]):
        raise ValueError("Opposite readers must have opposite signs")
    signs = np.ones(fine.homes.shape, dtype=np.int8)
    for i in range(3):
        signs[i::4, 0] = a[:, i]
        signs[i::4, 2] = a[:, i - 1]
    signs[3::4] = -1
    if rule == "hinge":
        _pair_midpoints(old, fine, signs)
    assert np.array_equal(signs, -signs[fine.across, fine.back])
    expected = targets(fine, rule)
    expected[: old.n_corners] = law.votes(old, a)
    assert np.array_equal(law.votes(fine, signs), expected)
    return signs


class ParentReading(NamedTuple):
    opening: tuple[int, int, int]
    reversals: tuple[int, int, int]
    settled: tuple[int, int, int]
    first_mean: int


def parent_reading(first, second):
    """Decode one parent's signs and first exact mean at its central child.

    Pass native lanes 0,1,2 on receipt 1 and receipt 2 after launch.
    The checks detect some mismatches. They cannot certify the preparation.
    """
    words = np.asarray([first, second])
    if words.shape != (2, 3) or words.dtype.kind != "i":
        raise ValueError("Expected two exact signed integer triplets")
    # Child i at old vertex i sends to central slot i-1.
    d, z = [], []
    for i in range(3):
        a, b = int(words[0, i - 1]), int(words[1, i - 1])
        if abs(a) not in (9, 12, 15) or (b - 9) % 6:
            raise ValueError("Invalid magnitude or residue")
        d.append(abs(a) // 3 - 3)
        z.append((1 if a > 0 else -1) * ((b - 9) // 6))
    total, remainder = divmod(sum(d), 2)
    flips = tuple(total - d[i - 1] for i in range(3))
    if remainder or total > 2 or not set(flips) <= {0, 1}:
        raise ValueError("Impossible reversal pattern")
    # Three binary signs have an equal adjacent pair. Its sum gives both.
    same = [abs(x) >= 6 for x in z]
    if not any(same) or any(2 < abs(x) < 6 or abs(x) > 10 for x in z):
        raise ValueError("Invalid exterior sum")
    j = same.index(True)
    signs = [0] * 3
    signs[j] = -1 if z[j] > 0 else 1
    for k in (1, 2):
        i = (j + k) % 3
        signs[i] = signs[i - 1] * (1 if same[i] else -1)
    for i in range(3):
        if same[i] and (signs[i] != signs[i - 1] or z[i] * signs[i] >= 0):
            raise ValueError("Inconsistent incident signs")
    opening = tuple(s * (1 - 2 * x) for s, x in zip(signs, flips))
    mean = sum(z) + sum(s * (3 + x) for s, x in zip(signs, flips))
    return ParentReading(opening, flips, tuple(signs), mean)


def parent_launch(old, readings):
    """Pool one ParentReading per centre in parent order for a coarse prediction."""
    if len(readings) != old.n_homes:
        raise ValueError("Expected one reading per parent")
    signs = np.asarray([r.settled for r in readings], dtype=np.int8)
    flips = np.asarray([r.reversals for r in readings], dtype=np.int64)
    if not np.array_equal(signs, -signs[old.across, old.back]):
        raise ValueError("The two settled orientations disagree")
    if not np.array_equal(flips, flips[old.across, old.back]):
        raise ValueError("The two reversal records disagree")
    return signs, law.start(old, 3 + flips.sum(axis=1))
