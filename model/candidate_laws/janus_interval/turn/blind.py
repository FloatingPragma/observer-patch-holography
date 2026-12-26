"""Identify both an unknown contact matching and the amount of shared activity."""

from collections import Counter
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np

from ...janus_carry.trial import check, encoded, neighbours
from . import angles, orientation, rule, shared

RECORD = Path(__file__).with_name("blind.json")
PANELS = ((14891000, 4, "shared", 7), (14891100, 2, "local", 8),
          (14891200, 5, "shared", 9), (14891300, 3, "shared", 11))
REPEATS = 96


def partners(near, x):
    return [next(j for j in row if ((x >> i) ^ (x >> j)) & 1)
            for i, row in enumerate(near)]


def choose(near, panel):
    scores = []
    for x in shared.openings(near):
        edges = [(i, j) for i, j in enumerate(partners(near, x)) if i < j]
        counts = Counter(11*row[i]+row[j] for row in panel for i, j in edges)
        scores.extend(angles.score(counts, angles.table(age, True)) for age in range(1, 12))
    # Under the independent control every matching gives the same product.
    scores.extend(angles.score(counts, angles.table(age, False)) for age in range(1, 12))
    best, gap = angles.select(scores)
    if best == -1:
        return [None, None, gap]
    return [best//11, 1+best%11, gap]


def cycles(left, right):
    """Half the lengths of alternating cycles. A shared pair contributes one."""
    remaining = set(range(len(left)))
    sizes = []
    while remaining:
        i = start = min(remaining)
        n = 0
        while True:
            remaining.remove(i)
            j = left[i]
            remaining.remove(j)
            n += 1
            i = right[j]
            if i == start:
                break
        sizes.append(n)
    return tuple(sorted(sizes))


UNIT = 10**8


def up(a, b):
    return (a+b-1)//b


def root_up(n):
    return isqrt(n-1)+1 if n else 0


def upper_matrix(age, common):
    """Integer upper bounds on UNIT times square roots of joint probabilities."""
    # Entries of 72 times the one-end distribution are 22, 0, 10 or 5 ± sqrt(5).
    lo = isqrt(5*UNIT**2)
    def weight(i, j):
        if not i:
            return 22*UNIT
        gap = (i-1-j) % 5
        plus = i <= 5
        if gap == 0:
            return 10*UNIT if plus else 0
        return 5*UNIT + (lo+1 if plus == (gap in (1, 4)) else -lo)

    rows = [[weight(i, j) for j in range(5)] for i in angles.CODES]
    denom = 6**age
    weights = [int(p*denom) for p in angles.distribution(age)]
    def total(row):
        return sum(a*w for a, w in zip(row, weights, strict=True))
    def entry(a, b):
        if common:
            return root_up(up(total([x*y for x, y in zip(a, b, strict=True)]), 72**2*denom))
        return root_up(up(total(a)*total(b), (72*denom)**2))
    return np.array([[entry(a, b) for b in rows] for a in rows], dtype=np.int64)


def affinity(a, b, components):
    # Every product below UNIT has at most 11 terms of size UNIT squared.
    def multiply(left, right):
        assert left.max() <= UNIT and right.max() <= UNIT
        return (left @ right + UNIT-1)//UNIT

    step = multiply(a, b)
    power = step
    result = UNIT
    for length in range(1, max(components)+1):
        for _ in range(components[length]):
            result = up(result*int(np.trace(power)), UNIT)
        if length < max(components):
            power = multiply(power, step)
    return min(UNIT, result)


def bound(near, age, common, repeats):
    """Certified upper bound in millionths for a wrong or undecided panel."""
    matches = [partners(near, x) for x in shared.openings(near)]
    truth = upper_matrix(age, common)
    # All choices have the same cycle types. Represent the local law in any pairing.
    total = 0
    for index, rival in enumerate([*matches, matches[0]]):
        paired = index < len(matches)
        components = Counter(cycles(matches[0], rival))
        for t in range(1, 12):
            if t == age and ((index == 0 and common) or (not paired and not common)):
                continue
            total += affinity(truth, upper_matrix(t, paired), components)**repeats
    return min(10**6, up(total*root_up(angles.THRESHOLD*10**12), UNIT**repeats))


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    launches = shared.openings(near)
    pages, journals = sha256(), sha256()
    results = []
    for seed, index, mode, age in PANELS:
        early, late = [], []
        for offset in range(REPEATS):
            devices = [orientation.Instrument(i == 43, 2 if i == 45 else None) for i in range(80)]
            books = rule.settle(1, seed+offset, launches[index], mode, instruments=devices)
            check(books, near)
            assert devices[45].trigger == 6
            for panel, t in ((early, 1), (late, age)):
                panel.append([shared.angle(log[0].reply, log[t].reply) for log in books])
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())
        results.append(dict(first=seed, early=choose(near, early), late=choose(near, late)))
    return dict(pages=pages.hexdigest(), journals=journals.hexdigest(),
                panels=results, releases=REPEATS)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
