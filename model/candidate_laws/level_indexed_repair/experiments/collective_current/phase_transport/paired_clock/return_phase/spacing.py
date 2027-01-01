"""Local signatures of a three-gap clock and exact minimal energy realizations."""

from fractions import Fraction as F
from itertools import accumulate, permutations
from math import lcm
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("read.py")))


def signatures(word):
    """A possible common delay of three receipts, applied zero to three times."""
    return {word[j : j + 12 : 3] for j in range(12)}


def local():
    counts = {}
    for held in (False, True):
        for (level, rot, desc, fixed), mask, (a, _, _) in R["books"](held):
            if level != 202 or mask not in R["MASKS"]:
                continue
            word = tuple(a.payers[:27])
            assert len(word) == 27 and word[12:] == word[:-12]
            assert len(signatures(word)) == 12
            plain = tuple(side for ordinal, side in word)
            assert len(signatures(plain)) == (5 if rot == 1 else 12)
            group = counts.setdefault((rot, desc, fixed), set())
            group.add(word[:12])
    assert len(counts) == 6
    for group in counts.values():
        word = next(iter(group))
        assert {word[i:] + word[:i] for i in (0, 3, 6, 9)} == group
    return sum(map(len, counts.values()))


def minimum(gaps):
    """Gaps given exactly as positive fractions of A's three-receipt interval."""
    assert len(gaps) == 3 and sum(gaps) == 1 and min(gaps) > 0
    d = lcm(*(g.denominator for g in gaps))
    if d % 3 or any(int(g * d) % 3 == 0 for g in gaps):
        return None
    # For each nonzero separation verify a 4-term or 3-term zero sum
    # by an exact primitive-root test. Times are in A's own units of T.
    m = d // 3
    times = list(accumulate(gaps * 4, initial=F(0)))
    assert times[-1] == 4
    for i in range(12):
        for j in range(i + 1, 12):
            separation = (times[j] - times[i]) / 4
            across = separation.denominator in (2, 4)
            within = (4 * m * separation).denominator == 3
            assert across or within
    levels = {r + 4 * m * j for j in range(3) for r in range(4)}
    assert len(levels) == 12
    mean = F(sum(levels), 12)
    assert mean == F(3, 2) + 4 * m
    return mean


def controls():
    assert minimum((F(1, 3),) * 3) == F(11, 2)
    for pattern in set(permutations((F(1, 6), F(1, 6), F(2, 3)))):
        assert minimum(pattern) == F(19, 2)
    assert minimum((F(1, 4), F(1, 4), F(1, 2))) is None
    assert minimum((F(1, 9), F(4, 9), F(4, 9))) == F(27, 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("A books with twelve distinguishable positions", local())
    controls()
    print("Equal, unequal, excluded and nine-part checks passed")
