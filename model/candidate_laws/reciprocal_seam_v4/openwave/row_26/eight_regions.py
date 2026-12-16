"""All ordinary and conditional entropies of the two fixed reports."""

from collections import Counter, defaultdict
from math import lcm
from fractions import Fraction
from pathlib import Path
import json
import numpy as np

from . import bin_profile as bp, outside_centre as oc, live_partitions as lp

OUT = Path(__file__).with_suffix(".json")


def table():
    n = bp.n
    effects = np.zeros((4, 4, 20, 20), complex)
    ks = oc.branches()
    for i, block in enumerate(bp.ex.BINS):
        for j in block:
            s, t, u, _, w = map(int, f"{j:05b}")
            for row, word in zip(ks[j], n.WORDS, strict=True):
                a, _, e, f = (z // 4 for z in word[:2] + word[4:])
                out = bp.blind.decode(s, t, u, w, a, e, f)
                effects[i, out] += np.outer(row.conj(), row)
    assert np.array_equal(effects.sum(axis=(0, 1)), n.ID)
    assert np.array_equal(effects.sum(axis=0), bp.blind.panel()[1])
    assert np.array_equal(
        np.trace(effects, axis1=2, axis2=3),
        2.5 * np.array([[1, 1, 1, 1], [1, 1, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]]),
    )
    return bp.measures([x for x in effects.reshape(-1, 20, 20) if x.any()])


def slope_groups(dy):
    groups = defaultdict(list)
    for p in lp.partitions(8):
        key = np.zeros((4, 4), np.int64)
        refinement = 0
        for block in p:
            # Pairs in the same block, including the diagonal.
            refinement |= sum(1 << (8 * a + b) for a in block for b in block)
            # The ln(8) term vanishes since the total mass is fixed.
            key -= dy[list(block)].sum(axis=0)[:, None] * np.array(
                lp.factors(len(block))[:4]
            )
        groups[key[2:].tobytes()].append((refinement, key[:2]))
    return groups


def pairs(groups, den):
    counts = Counter()
    matched = set()
    admissible = 0
    for entries in groups.values():
        for outer, x in entries:
            for inner, y in entries:
                if inner & ~outer:
                    continue
                admissible += 1
                if np.array_equal(x, y):
                    continue
                # Both slope vectors vanish on the nuisance directions
                # after subtraction. Compare each prime separately.
                f, r = y - x
                if np.array_equal(f, r):
                    assert not f[1:].any() and abs(int(f[0])) * 16 == den * 9
                    kind = "positive total" if f[0] > 0 else "negative total"
                    if f[0] > 0:
                        matched.add((inner, outer))
                else:
                    assert np.array_equal(87 * f, -322 * r)
                    kind = "opposite signs"
                counts[kind] += 1

    def mask(blocks):
        return sum(1 << (8 * i + j) for block in blocks for i in block for j in block)

    cls = ((0, 1, 2, 3), (4, 5), (6,), (7,))
    expected = {(mask(cls), mask([range(8)]))}
    for p in lp.partitions(4):
        expected.add((mask((*p, *cls[1:])), mask((*p, (4, 5, 6, 7)))))
    assert matched == expected and len(matched) == 16
    return dict(counts), admissible


def report():
    rows = table()
    den = lcm(*(v.denominator for row in rows for v in row))
    dy = np.array([[int(v * den) for v in row] for row in rows], np.int64)
    assert dy.shape == (8, 4) and np.max(abs(dy)) < 10**7 and not dy.sum(axis=0).any()
    groups = slope_groups(dy)
    assert sum(map(len, groups.values())) == 4140
    ordinary = []
    zero = np.zeros((2, 4), np.int64)
    for mask, fr in groups[zero.tobytes()]:
        f, r = fr
        if not fr.any():
            continue
        if np.array_equal(f, r):
            assert not f[1:].any() and Fraction(int(f[0]), den) == Fraction(9, 16)
            ordinary.append(["positive total", mask])
        else:
            assert np.array_equal(87 * f, -322 * r)
            ordinary.append(["opposite signs", mask])
    # A pair is nested iff the equivalence matrix of the finer partition
    # has no 1 outside that of the coarser one. Count by the finer size.
    bell = [sum(1 for _ in lp.partitions(i)) for i in range(9)]
    total = sum(bell[len(p)] for p in lp.partitions(8))
    nonzero, admissible = pairs(groups, den)
    return dict(
        source="blind_bins.json",
        rows=[[str(x) for x in row] for row in rows],
        ordinary_counts=dict(Counter(k for k, _ in ordinary)),
        nested_including_equal=total,
        unchanged_on_both_controls=admissible,
        nonzero_conditional=nonzero,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
