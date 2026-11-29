"""Detector refusals and mere changes of tag names must not invent a family ordering."""
from itertools import permutations

from .__main__ import decode, interval


def test_all_renamings_preserve_the_assignment():
    n = 1000
    counts = [[0, 570, 350], [0, 0, 0], [0, 680, 0]]
    lost = [60, 20, 100]
    for names in permutations(range(3)):
        ordered = [[counts[i][j] for j in names] for i in names]
        result = decode(ordered, [lost[i] for i in names], n, 0.00001)
        assert result["compatible_orders"] == [[names.index(i) for i in (1, 2, 0)]]


def test_unknown_reverse_outcomes_can_erase_the_apparent_direction():
    c = [[0, 450, 0], [10, 0, 0], [0, 0, 0]]
    assert decode(c, [0, 0, 0], 1000, 0.001)["directions"] == [[0, 1]]
    ambiguous = decode(c, [0, 600, 0], 1000, 0.001)
    assert not ambiguous["directions"]
    assert len(ambiguous["compatible_orders"]) == 6


def test_equal_pointers_and_a_cycle_are_distinguishable():
    assert len(decode([[0] * 3] * 3, [0] * 3, 1000, 0.001)["compatible_orders"]) == 6
    cycle = [[0, 500, 0], [0, 0, 500], [500, 0, 0]]
    assert decode(cycle, [0, 0, 0], 1000, 0.001)["compatible_orders"] == []
    assert interval(0, 1000, 1000, 0.001) == (0.0, 1.0)
