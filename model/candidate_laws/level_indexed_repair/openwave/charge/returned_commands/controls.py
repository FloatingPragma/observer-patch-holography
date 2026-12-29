"""Exact crossed orders on a clock/shift triple and an imitating doublet."""

from fractions import Fraction as F


def apply(word, dimension, start):
    index, phase = start, 0
    for command in word:
        if command == "A":
            index = (index + 1) % dimension
        elif command == "B":
            phase = (phase + index) % 3
        else:
            raise ValueError(command)
    return index, phase


def check():
    for j in range(3):
        for k in (1, 2, 3):
            x, p = apply("A" * k + "B", 3, j)
            y, q = apply("B" + "A" * k, 3, j)
            assert x == y and (p - q) % 3 == k % 3
    assert apply("AB", 2, 0) == (1, 1) and apply("BA", 2, 0) == (1, 0)
    assert apply("AAB", 2, 0) == apply("BAA", 2, 0) == (0, 0)
    assert apply("AAA", 2, 0) == (1, 0)
    assert 3 * F(1, 5) - 4 * F(1, 5) ** 3 == F(71, 125)
    return "71/125"


if __name__ == "__main__":
    assert __debug__
    print("Exact held visibility ceiling:", check())
