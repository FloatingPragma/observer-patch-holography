"""Unmarked input schedules for equal parts and composite calibration tests."""

from itertools import combinations_with_replacement

GAINS = (1, 3, 8, 21, 55)
HALF_TURN = (0, 2, 2, 4)


def programs():
    # Positions are zero based. A fresh external payer supplies every input.
    trials = {
        "one-original": ("caught",),
        "one-middle": (2,),
        "one-second": (1,),
    }
    for offset, bias in ((0, ()), (72, HALF_TURN)):
        first = (0, 1) + bias
        second = (0, 0, 0, 0) + bias
        trials[f"first-{offset}"] = first
        trials[f"second-{offset}"] = second
        trials[f"pooled-{offset}"] = first + second

    # Fix equal purchase prices on all separately prepared components.
    schedules = {}
    for word in combinations_with_replacement(range(5), 7):
        reading = sum(GAINS[j] for j in word) % 144
        schedules.setdefault(reading, word)
    for i, (u, d) in enumerate(((2, 143), (50, 47), (98, 95))):
        first, second = schedules[u], schedules[d]
        trials[f"u{i}"], trials[f"d{i}"] = first, second
        trials[f"ud{i}"] = first + second
        trials[f"uud{i}"] = first + first + second
        trials[f"udd{i}"] = first + second + second
    return trials
