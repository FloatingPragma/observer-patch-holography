"""Predict a third panel from two nonoverlapping groups, without any sender book."""

from fractions import Fraction
from math import comb

import numpy as np


def panel(index):
    start = 20 * (index % 4)
    return slice(start, start + 20)


def predict(codes, fixed, p, first, second, decide):
    # Seven words give six internal comparisons.
    a = panel(p + 1)
    b = panel(p - 1)
    c = panel(p + 2)
    all_early = tuple(np.concatenate(x) for x in zip(first, second, strict=True))
    decisions = []
    for which, early in ((a, first), (b, second), (np.r_[a, b], all_early)):
        winners = decide(codes[:, which, :6], *early)
        decisions.append(winners[0] if len(winners) == 1 else None)
    index = decisions[-1]
    if index is None:
        pred = control = np.zeros((20, 2), dtype=np.int64)
    else:
        pred = codes[index, c, 7:]
        control = fixed[index, c, 7:]
    return decisions, pred, control


def compare(codes, fixed, pairs, decide):
    counts = dict(
        single=[0, 0],
        unresolved=[0, 0, 0],
        agree=0,
        both=0,
        pooled=0,
        proposed=0,
        score=0,
        against=0,
        disputed=0,
        margin=0,
        wins=0,
        losses=0,
        ties=0,
    )
    for p in range(4):
        launches = panel(p)
        records = []
        for i, (signal, power) in enumerate(pairs[launches]):

            def early(j):
                return signal[panel(j), :6].copy(), power[panel(j), :6].copy()

            decisions, pred, alt = predict(
                codes[launches], fixed[launches], p, early(p + 1), early(p - 1), decide
            )
            for j, chosen in enumerate(decisions):
                counts["unresolved"][j] += int(chosen is None)
                if j < 2:
                    counts["single"][j] += int(chosen == i)
            a, b, c = decisions
            counts["agree"] += int(a is not None and a == b)
            counts["both"] += int(a == b == i)
            counts["pooled"] += int(c == i)
            # The held-out group starts at word eight.
            held = signal[panel(p + 2), 7:]
            records.append((pred, held))
            counts["proposed"] += int(np.count_nonzero(pred))
            counts["score"] += int((pred * held).sum())
            counts["against"] += int((alt * held).sum())
            counts["disputed"] += int(np.count_nonzero(alt != pred))
            counts["margin"] += int(((pred - alt) * held).sum()) // 2
        for (u, x), (v, y) in zip(records[:10], records[10:], strict=True):
            gap = int(((u - v) * (x - y)).sum())
            counts["wins" if gap > 0 else "losses" if gap < 0 else "ties"] += 1
    return counts


def tail(rows):
    wins = sum(r["wins"] for r in rows)
    n = wins + sum(r["losses"] for r in rows)
    return Fraction(sum(comb(n, k) for k in range(wins, n + 1)), 2**n)
