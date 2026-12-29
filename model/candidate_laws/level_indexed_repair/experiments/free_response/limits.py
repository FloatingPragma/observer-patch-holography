"""Finite exclusions on the stated guide. No sphere engine or observer archive."""

from itertools import combinations, permutations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from decode import (
    ARMS, JOINTS, WORDS, assignments, compile_tables, reading,
)


CLEAN = {w: next(iter(assignments(w, 0))) for w in WORDS if "X" not in w}


def separates(sites):
    """Can each catcher read its own inlet without asking the others?"""
    keys = [{}, {}, {}]
    paint = {u: 1 << k for k, u in enumerate(sites)}
    for w, expected in CLEAN.items():
        for table, entry, who in zip(keys, reading(w, paint), expected):
            if table.setdefault(entry, who) != who:
                return False
    return True


def placements():
    roster = sum(ARMS, ())
    # If two trials agree on every single bit, taking arbitrary unions
    # cannot give this observer the missing distinction.
    for i in range(3):
        other = tuple("P" if k == i else "I" for k in range(3))
        base = tuple("III")
        assert CLEAN[base][i] != CLEAN[other][i]
        assert all(reading(base, {u: 1})[i][0] == reading(other, {u: 1})[i][0]
                   for u in roster)
    for k in range(5):
        assert not any(separates(c) for c in combinations(roster, k))
    best = {frozenset(c) for c in combinations(roster, 5) if separates(c)}
    expected = set()
    for i in range(3):
        for a, pair, b in product(ARMS[i][:3], combinations(ARMS[(i+1) % 3][:3], 2),
                                  ARMS[(i+2) % 3][:3]):
            expected.add(frozenset((JOINTS[i], a, *pair, b)))
    assert best == expected and len(best) == 81
    assert all(any(u % 2 for u in c) for c in best)
    return len(best)


def distinctions():
    for far in (False, True):
        for prefer in (False, True):
            table = compile_tables("source", prefer, far)[1]
            cases = {(turn, w) for results in table.values() for turn, w, _ in results}
            assert cases == set(product(range(2), WORDS))
            ties = [s for s in table.values() if len(s) > 1]
            assert len(ties) == (0 if prefer else 2)
            for s in ties:
                assert len({turn for turn, _, _ in s}) == 1
                assert {"".join(w) for _, w, _ in s} == {"IPI", "IPX"}
                assert {len(q) for _, _, q in s} == {1, 2}
    assert all(len(assignments(w, 0)) == 2 ** w.count("X") for w in WORDS)


def weight_contrasts():
    # A and its three swaps are available on both orientations. Comparing
    # each with A tests the three pairwise differences of the cyclic gaps.
    all_orders = set(permutations(range(3)))
    assert {next(iter(assignments(w, turn))) for w in CLEAN for turn in (0, 1)} == all_orders
    assert {p for p in all_orders if any(i == j for i, j in enumerate(p))} <= set(CLEAN.values())
    # For any nonconstant projected coordinate triple, the graph connecting
    # unequal coordinates is connected. Only equality patterns matter.
    for x in product(range(3), repeat=3):
        if len(set(x)) == 1:
            continue
        for i, j in combinations(range(3), 2):
            assert x[i] != x[j] or any(x[i] != k and k != x[j] for k in x)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    distinctions()
    weight_contrasts()
    print("Successful five-mark placements:", placements())
