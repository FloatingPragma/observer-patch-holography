"""Compare the registered door rule with an inlet-order explanation."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
LOG = LAB["LOG"]


def pair(h):
    # The first payer follows all three ordinary issues. The next receipt
    # requires no intervening ordinary issue. Either can cross the book cut.
    a, b = LAB["starts"](LOG[h])
    if b != a+1:
        a, b = b, a
    return LOG[h][a], LOG[h][b]


def correction(first, second, pilot):
    """Two endpoint offsets in a book with the specified three inlet ranks."""
    assert sorted((first, second, pilot)) == [0, 1, 2]
    return int(first < pilot)-int(second < pilot)


def score(rows):
    counts, examples, by_position = Counter(), {}, {}
    for h, (u, direction) in LAB["enrolled"]().items():
        word = rows[h]
        first, second = pair(h)
        cut = word.index(first)
        word = word[cut:]+word[:cut]
        mark = ("in", u, 0)
        n = word.index(second)-1
        assert word[1:1+n] == [mark]*n and word.count(mark) == 2
        if n == 0:
            assert word[2] == word[-1] == mark
        counts[direction, n] += 1
        issues = [v for a, v, _ in word if a == "out"]
        position = (issues.index(first[1]), issues.index(second[1]))
        by_position.setdefault(position, set()).add(n)
        examples.setdefault((direction, n), h)
        order = sorted((first[1], second[1], u))
        assert n == 1+correction(*(order.index(v) for v in (first[1], second[1], u)))
    assert counts == {(1, 0): 60, (1, 1): 79, (1, 2): 39,
                      (2, 0): 19, (2, 1): 142, (2, 2): 20}
    assert len(by_position) == 6 and all({0, 2} <= hits for hits in by_position.values())
    return counts, examples


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    print("Door direction and number of marks", *score(LAB["check"](True)))
