"""Tests of rate assignments on the common observer readings.

These computations concern masks and linear relations only. They neither
advance a sphere nor supply data to the repair.
"""

from collections import Counter
from functools import cache

from ..janus_carry.cycle import rotations
from .readings import apply, dependencies, masks, neighbours


@cache
def lap(v):
    return apply(neighbours(1), v)


def combine(columns, bits):
    value = 0
    for i, v in enumerate(columns):
        if bits >> i & 1:
            value ^= v
    return value


def rank(columns):
    return len(columns) - len(list(dependencies(enumerate(columns))))


def permute(v, image):
    return sum(1 << j for i, j in image.items() if v >> i & 1)


@cache
def atlas():
    turns = list(rotations(neighbours(1)))
    ring = {p[0] for p in turns if masks(p[0]) == masks(0)}
    representatives = {}
    for p in turns:
        representatives.setdefault(min(p[i] for i in ring), p)
    return turns, [p for p in turns if p[0] in ring], representatives


def invariant_modes(turns):
    orbits = sorted({sum(1 << j for j in {p[i] for p in turns}) for i in range(80)})
    equations = [v ^ lap(v) ^ lap(lap(v)) for v in orbits]
    modes = [0]
    for relation in dependencies(enumerate(equations)):
        mask = combine(orbits, relation)
        modes += [v ^ mask for v in modes]
    return modes


def pairs(v):
    return tuple((w, lap(w)) for w in (permute(v, p) for p in atlas()[2].values()))


def relations(patches):
    return list(dependencies(enumerate(m for pair in patches for m in pair)))


def constraints(patches):
    """For each relation, give each patch's contribution to its next change."""
    return [
        [lap(combine(pair, (rel >> (2*i)) & 3)) for i, pair in enumerate(patches)]
        for rel in relations(patches)
    ]


def penalties():
    """Rank of constraints on a launch, by the number of immediate patches."""
    equations = constraints(pairs(masks(0)[0]))
    result = Counter()
    for fast in range(1 << 12):
        loss = rank([combine(row, fast) for row in equations])
        result[fast.bit_count(), loss] += 1
    return result


def census():
    """Count allowed rate bits for every rotation-respecting mask."""
    _, stabilizer, _ = atlas()
    counts = Counter()
    for v in invariant_modes(stabilizer):
        if v:
            equations = constraints(pairs(v))
            # Each coordinate of a relation must vanish for every launch.
            rows = [
                sum(((m >> h) & 1) << i for i, m in enumerate(row))
                for row in equations for h in range(80)
            ]
            counts[24 - len(equations), 12 - rank(rows)] += 1
    return counts


if __name__ == "__main__":
    print("By mask rank and number of free rate bits:", census())
    print("By immediate patches and lost launch bits:", sorted(penalties().items()))
