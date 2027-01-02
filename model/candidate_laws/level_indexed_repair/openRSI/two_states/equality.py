"""Equality records at odd and even complexity and one strict control."""

from fractions import Fraction as Q


def complexity(word):
    return next(i for i in range(1, len(word) + 1) if word[i:] in word[:-1])


def probability(word, start, rows, h):
    """Rows are indexed by source state H=0 or L=1, bit and destination."""
    assert all(sum(map(sum, row)) == h + 1 for row in rows)
    mass = [int(start == i) for i in (0, 1)]
    for bit in word:
        mass = [sum(mass[i] * rows[i][int(bit)][j] for i in (0, 1)) for j in (0, 1)]
    return Q(sum(mass), (h + 1) ** len(word))


def check(h):
    no = [0, 0]
    tick = [([0, h + 1], no), ([h, 0], [1, 0])]
    cycle = [([0, h + 1], no), ([1, 0], [h, 0])]
    early = [([1, h], no), (no, [h + 1, 0])]
    r = "01" * h + "00"
    s = "0" * (2 * h) + "1"
    target = Q(h**h, (h + 1) ** (h + 1))
    odd = 2 * h + 1
    for word, start, rows, d in [
        (s, 1, tick, odd),
        (s + "0", 1, tick, odd),
        ("0" + s, 0, tick, odd + 1),
        ("0" + s + "0", 0, tick, odd + 1),
        (r, 0, cycle, odd),
        (r + "0", 0, cycle, odd),
        ("1" + r, 1, early, odd + 1),
    ]:
        assert complexity(word) == d
        assert probability(word, start, rows, h) == target
    control = "1" + r + "0"
    assert complexity(control) == odd + 1
    assert probability(control, 1, early, h) == target / (h + 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for h in range(2, 51):
        check(h)
    print("Seven equality words and a strict control for h = 2 through 50.")
