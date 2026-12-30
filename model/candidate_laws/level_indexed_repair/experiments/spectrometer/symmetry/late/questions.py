"""Two late questions. No repair records enter the target calculation."""

from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np


WORDS = ("BABABA", "BABBAA", "ABAABB", "ABABAB")
KEY = ((1, 1), (-1, 1), (-1, -1), (1, -1))


def rotations(k):
    """cos(2 k beta) in rational arithmetic for cos(beta) = -1/sqrt(5)."""
    x, y = F(1), F(-3, 5)
    for _ in range(abs(k)):
        x, y = y, 2 * F(-3, 5) * y - x
    return x


def target():
    """Independent doublet computation. Prepare A up and read A up or down."""
    a = np.diag([1, -1])
    b = np.array([[-1, 2], [2, 1]]) / sqrt(5)
    half = {"A": -a, "B": -b}
    score = F(0)
    for k, word, pair in zip((-3, -1, 1, 3), WORDS, KEY, strict=True):
        assert word.count("A") == word.count("B") == 3
        for sign, request, shift in zip(pair, ("AABB", "BABA"), (0, -2), strict=True):
            state = np.array([1., 0.])
            for letter in word + "AABB" + request:
                state = half[letter] @ state
            expected = (1 + sign * rotations(k + shift)) / 2
            assert abs(state[int(sign == -1)]**2 - float(expected)) < 1e-13
            score += expected / 8
    return score


def best(channels):
    """Enumerate all encodings. Decode each question by the majority in each bin."""
    optimum = 0
    for assignment in product(range(channels), repeat=4):
        total = 0
        for group, i in product(range(channels), range(2)):
            row = [KEY[k][i] for k, m in enumerate(assignment) if m == group]
            total += max(row.count(1), row.count(-1))
        optimum = max(optimum, total)
    return F(optimum, 8)


if __name__ == "__main__":
    print(target(), [best(i) for i in range(1, 5)])
