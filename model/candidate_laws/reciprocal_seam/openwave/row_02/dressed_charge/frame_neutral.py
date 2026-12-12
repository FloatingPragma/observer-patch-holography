"""Neutral labels and two custody words, attached to the thirty charged arms."""

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import json
from math import factorial, perm
from operator import index

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from . import frame_arms as arms

SIZE, BITS, U = arms.SIZE, 5, 4
STEM = (3010, 3011)
DEPTH = 17
PERIOD = BITS*(4*DEPTH-1)
STAGES = range(SIZE-1, 0, -1)
ORDER = tuple(range(1, SIZE+1))


@cache
def layout():
    """Grow 32 five-owner registers in breadth-first order, off the charged tree."""
    graph = arms.graph()
    busy, _ = arms.blank()
    anchor, root = STEM
    with np.load(arms.source.fixed.fork.JOURNAL, allow_pickle=False) as journal:
        status = journal["primary_rows"][:, 4:7] >> 4
        e = journal["electric"]
    quiet = ((status != 1) & ((status == 3) | (e[:, :3] == 0))).all(axis=1)
    if (busy[anchor] != 0 or root in busy or root not in graph[anchor]
            or not quiet[anchor] or not quiet[root]):
        raise ValueError("Missing quiet stem")
    depth, tree, queue = {root: 0}, [], deque([root])
    while len(depth) < (SIZE+2)*BITS:
        i = queue.popleft()
        for j in graph[i]:
            if j in busy or j in depth or not quiet[j]:
                continue
            depth[j] = depth[i]+1
            tree.append(tuple(sorted((i, j))))
            queue.append(j)
            if len(depth) == (SIZE+2)*BITS:
                break
    if max(depth.values()) != DEPTH:
        raise ValueError("Unexpected register depth")
    it = iter(depth)
    return tuple(zip(*[it]*BITS, strict=True)), tuple(tree)


@cache
def blank():
    """New owners and new fluxes only. The connecting seam remains idle."""
    sites, tree = layout()
    word = {owner: U*((value >> bit) & 1)
            for owners, value in zip(sites, ORDER+(0, 0), strict=True)
            for bit, owner in enumerate(owners)}
    for a in (0, U):
        for b in (0, U):
            t = swap_term(a, b)
            if CHARGE_THIRDS[a] or (t.left, t.right, t.flux, t.collar, t.amplitude) != (b, a, 0, None, 1):
                raise ValueError("A neutral transposition left a record")
    return word, dict.fromkeys((STEM,)+tree, 0)


def closed():
    word, flux = blank()
    old, active = arms.blank()
    links = {tuple(sorted((i, j))) for i in word.keys() | old.keys() for j in arms.graph()[i]}
    return tuple(sorted(links-flux.keys()-active.keys()))


def read(word):
    """Word values in slot order, least significant bit at the first owner."""
    if any(word[x] not in (0, U) for owners in layout()[0] for x in owners):
        raise ValueError("Non-binary stock")
    return tuple(sum((word[x] == U) << bit for bit, x in enumerate(owners))
                 for owners in layout()[0])


@cache
def exchange(i, j):
    sites, tree = layout()
    if not (0 <= i < len(sites) and 0 <= j < len(sites)):
        raise ValueError("Unknown register")
    steps = []
    if i != j:
        for x, y in zip(sites[i], sites[j], strict=True):
            steps.extend(arms.source.transpose(arms.route(tree, x, y)))
    if len(steps) > PERIOD:
        raise ValueError("Word route exceeds the common slot")
    return tuple(steps)+(None,)*(PERIOD-len(steps))


def program(pairs):
    swaps = tuple(step for i, j in pairs for step in exchange(i, j))
    return dict(swaps=swaps, steps=len(swaps))


def choices(target):
    """Recover the Fisher–Yates digits from a terminal list of distinct labels."""
    target = tuple(map(index, target))
    if sorted(target) != list(ORDER):
        raise ValueError("Expected the thirty labels once each")
    at, digits = list(ORDER), []
    for i in STAGES:
        j = at.index(target[i])
        digits.append(j)
        at[i], at[j] = at[j], at[i]
    return tuple(digits)


def _digits(control):
    digits = tuple(map(index, control))
    if len(digits) != len(STAGES) or any(not 0 <= j <= i for i, j in zip(STAGES, digits)):
        raise ValueError("Unknown control digit")
    return digits


def uncompute(control, target):
    """Subtract the predicted digits, reversibly, on the orthogonal word basis."""
    return tuple((d-j) % (i+1) for i, d, j in zip(STAGES, _digits(control), choices(target)))


def shuffle(control, alternating=True):
    """One coherent routing branch. The sign is a supplied phase on the control."""
    digits = _digits(control)
    phase = (-1)**sum(i != j for i, j in zip(STAGES, digits)) if alternating else 1
    return dict(**program(zip(STAGES, digits)), sign=phase)


def transfer(permutation):
    """Move ordinary slot i to permutation[i]. Custody slots remain in place."""
    p = tuple(map(index, permutation))
    if sorted(p) != list(range(SIZE)):
        raise ValueError("Expected a permutation of the thirty slots")
    digits = choices(p.index(i)+1 for i in range(SIZE))
    return program(zip(STAGES, digits))


def _holes(holes):
    h = tuple(map(index, holes))
    if len(h) > 2 or any(i < 0 or i >= SIZE for i in h):
        raise ValueError("Expected at most two ordinary slots")
    return h


def extract(holes):
    """Book a full period even when the second source is already empty."""
    return program((h, SIZE+j) for j, h in enumerate(_holes(holes)))


@dataclass(frozen=True)
class Branch:
    probability: Fraction
    sign: int
    slots: tuple
    labels: tuple
    custody: tuple


def branch(holes, labels=None, alternating=True):
    """Condition the normalized shuffle on the requested ordered custody words."""
    h = _holes(holes)
    k = len(h)
    labels = ORDER[:k] if labels is None else tuple(map(index, labels))
    if len(labels) != k or len(set(labels)) != k or not set(labels) <= set(ORDER):
        raise ValueError("Choose distinct nonzero labels, one per extraction")
    if len(set(h)) != k:
        return Branch(Fraction(0), 0, (), (), ())
    slots = tuple(i for i in range(SIZE) if i not in h)
    rest = tuple(v for v in ORDER if v not in labels)
    # Sign of the preimage with the remaining labels in increasing slot order.
    target = dict(zip(h, labels))
    target.update(zip(slots, rest))
    digits = choices(target[i] for i in range(SIZE))
    sign = (-1)**sum(i != j for i, j in zip(STAGES, digits)) if alternating else 1
    return Branch(Fraction(1, perm(SIZE, k)), sign, slots, rest, labels+(0,)*(2-k))


if __name__ == "__main__":
    print(json.dumps(dict(stem=STEM, registers=layout()[0], tree=layout()[1], closed=closed(),
                          period=PERIOD, projection_denominator=factorial(SIZE),
                          custody_denominators=[branch(range(k)).probability.denominator
                                                for k in (1, 2)])))
