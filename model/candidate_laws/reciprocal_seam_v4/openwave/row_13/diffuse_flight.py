"""Finite flight bounds for two simultaneous, freely located vacancy intervals."""

from fractions import Fraction as Q
import json
from math import ceil, floor
from pathlib import Path

from .three_returns import chart

OUT = Path(__file__).with_suffix(".json")
CASES = (
    (24, 29, 194),
    (80, 104, 151),
    (160, 220, 138),
    (160, 224, 114),
    (223, 303, 132),
)


def growth(r):
    """Smallest millionth G passing the two-port norm test."""
    lo, hi = 10**6, ceil(r * 10**6)
    while hi > lo + 1:
        mid = (lo + hi) // 2
        g = Q(mid, 10**6)
        if 2 * (g - 1 / g) ** 2 >= (r - 1 / r) ** 2:
            hi = mid
        else:
            lo = mid
    return Q(hi, 10**6)


def corrections(slots):
    return [
        int(i > 0 and slots[i - 1] < s) - int(i + 1 < len(slots) and slots[i + 1] < s)
        for i, s in enumerate(slots)
    ]


def bound(slots, displacement, ranks, sweeps, hundredths):
    r = Q(hundredths, 100)
    g = growth(r)
    offsets = corrections(slots)
    k = sum(sum(offsets[j - displacement : j]) for j in range(446, 446 + ranks))
    ratio = g ** (2 * ranks * sweeps - k) / r ** (displacement * ranks)
    return dict(
        sweeps=sweeps,
        r_hundredths=hundredths,
        g_millionths=int(g * 10**6),
        correction=k,
        upper_billionths=min(10**9, ceil(ratio**2 * 10**9)),
    )


def route(slots, d, guess):
    """Schedule using only the guessed initial vacancy, without any feedback."""
    x = [i for i in range(446, 456) if i != guess]
    goal = [446 + i - d * (2 if i < 3 else 1) for i in range(6)]
    for t in range(1, 7 * 456 + 1):
        moves = [
            i
            for i in range(6)
            if x[i] > goal[i]
            and (not i or x[i] - x[i - 1] > 1)
            and slots[x[i] - 1] == (t - 1) % 7 + 1
        ]
        yield [x[i] - 1 for i in moves]
        for i in moves:
            x[i] -= 1
        if x[:6] == goal:
            return
    raise AssertionError("Route exceeded the search window")


def calculate():
    data, slots = chart()
    entries = []
    for d, sweeps, r in CASES:
        routes = [len(list(route(slots, d, h))) for h in range(446, 456)]
        entries.append(
            dict(
                gap=d,
                **bound(slots, 2 * d - 1, 3, sweeps, r),
                latest_control=max(routes),
            )
        )
    prefix = bound(slots, 446 - 110, 1, 230, 142)
    length = 111 * (1 - Q(prefix["upper_billionths"], 10**9))
    n = Q(332, 2 * 108) - Q(928, 1000)
    p = (9 * length + Q(99 * 3239, 100)) / 108 - Q(446 * 9, 108) - Q(886, 1000)
    return dict(
        manifest=data["manifest"],
        holders=[data["holders"][i + 1] for i in (-1, 0, 110, 446, 455)],
        three_ranks=entries,
        first_rank_through_110=prefix,
        minimum_mean_debit_milli=dict(
            N_half=floor(n * 1000), P_first_99=floor(p * 1000)
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(calculate(), indent=2) + "\n")
