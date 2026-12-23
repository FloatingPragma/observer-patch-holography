"""Six Hinge releases with equal write totals and a measurable exterior count.

Run as a module to emit the two panels of observer records. Cell numbers are
the indices of Screen(0) with the default tree. Each launch is ordinal zero.
"""

import json
from fractions import Fraction
from itertools import combinations

import numpy as np

from . import law
from .screen import Screen

LINKS = ((0, 1), (0, 2), (7, 5), (7, 6))
RECEIVERS = (3, 8, 9, 11)
SEEDS = (321, 881)


def slot(screen, receiver, sender):
    (k,) = np.flatnonzero(screen.across[receiver] == sender)
    return k


def panel(seed):
    """Run every two-link reversal on one settled chart, in ab,ac,ad,bc,bd,cd order."""
    screen = Screen(0)
    base, _, _ = law.settle(screen, law.opening(screen, seed))
    for pair in combinations(LINKS, 2):
        opening = base.copy()
        for i, j in pair:
            k = slot(screen, i, j)
            opening[i, k] *= -1
            opening[j, screen.back[i, k]] *= -1
        signs, (h, k), counts = law.settle(screen, opening)
        repaired = zip(h.tolist(), screen.across[h, k].tolist())
        if sorted(map(sorted, repaired)) != sorted(map(sorted, pair)) or not np.array_equal(base, signs):
            raise ValueError("The selected releases require the default Level 0 tree")
        words = [law.start(screen, counts)]
        for _ in range(8):
            words.append(law.step(screen, signs, words[-1]))
        yield screen, opening, signs, np.stack(words)


def recover_counts(screen, signs, seventh, eighth):
    """Invert the recurrence for raw integer means, given the settled local signs."""
    later, last = seventh, eighth
    for _ in range(7):
        adjacent = (signs * later[screen.across]).sum(axis=1)
        earlier, remainder = np.divmod(last + 2 * adjacent, 9)
        if remainder.any():
            raise ValueError("Inconsistent late readings")
        later, last = earlier, later
    return later


def observe(screen, opening, signs, words):
    """Compare separate local meters without using the selected pair or repair log."""
    means, remainders = np.divmod(words.sum(axis=2), 3)
    if remainders.any():
        raise ValueError("Expected integer means")
    ports = [slot(screen, 0, j) for j in (1, 2)]
    repairs = (opening[0, ports] != signs[0, ports]).astype(int).tolist()
    arrivals = [int(words[1, 0, slot(screen, 0, j)]) for j in (1, 5)]
    first = means[1, list(RECEIVERS)].tolist()
    exterior = [int(v % 3 != 0) for v in first]
    a, b, c, d = exterior
    counts = recover_counts(screen, signs, means[7], means[8])
    return {
        "home0_repairs": repairs,
        "home0_first_words": arrivals,
        "first_exterior_means": first,
        "exterior": exterior,
        "X": int(means[0, 0]) - 3,
        "Y": sum(abs(v) == 12 for v in arrivals),
        "B": (a != b) + (c != d),
        "crossed": (a != c) + (b != d),
        "E": int(counts @ counts),
        "late_means": means[7:].tolist(),
    }


def comparison(rows, weights, retain=False):
    """Input distribution, conditional matrix and output distribution on recorded bins."""
    size = 4 if retain else 3
    joint = [[0] * size for _ in range(size)]
    if len(rows) != len(weights) or any(w < 0 for w in weights):
        raise ValueError("Expected one nonnegative weight per trial")
    for row, weight in zip(rows, weights):
        if retain:
            a, b = row["home0_repairs"]
            c = int(abs(row["home0_first_words"][1]) == 12)
            i, j = 2 * a + b, 2 * a + c
        else:
            i, j = row["X"], row["Y"]
        joint[i][j] += weight
    counts = list(map(sum, joint))
    if not all(counts):
        raise ValueError("Every input bin needs positive weight")
    source = tuple(Fraction(n, sum(counts)) for n in counts)
    matrix = tuple(tuple(Fraction(v, n) for v in row) for row, n in zip(joint, counts))
    target = tuple(Fraction(sum(col), sum(counts)) for col in zip(*joint))
    return source, matrix, target


def records():
    return {str(seed): [observe(*trial) for trial in panel(seed)] for seed in SEEDS}


if __name__ == "__main__":
    print(json.dumps(records(), indent=2))
