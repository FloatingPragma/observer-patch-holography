"""One field comparison per newly available single. All other choices stay fair."""

from math import erfc, exp, sqrt

import numpy as np
from scipy.special import erfc as tail

from ....unison_loom import reader

BOOKINGS = tuple(
    (level, 1630000 + 1000 * k + level)
    for level, count in ((1, 8), (2, 16))
    for k in range(count)
)


FOLLOWUP = tuple((2, 1670002 + 1000 * k) for k in range(16))


class Allocate:
    """A fresh instance for each booking. Neither branch reads future reports."""

    def __init__(self, replay=False):
        self.replay = replay
        self.fresh = None

    def __call__(self, loads, layers, lo, hi):
        if self.fresh is None:
            self.fresh = loads == 1
        if self.replay:
            return self.scalar(loads, layers[1], lo, hi)
        mean = (lo + hi) / 2
        rank = tail(abs(lo - hi) / sqrt(24))
        coins = (lo > hi).astype(np.uint8)
        for e, i, j, _, _ in layers[0]:
            a, b = loads[i].astype(int), loads[j].astype(int)
            sign = b - a
            odd = abs(sign) == 1
            first = odd & (self.fresh[i] | self.fresh[j])
            threshold = np.exp(-np.maximum(0, 1 + sign * mean[e]) / 3)
            hold = first & (rank[e] >= threshold)
            coins[e[hold]] = a[hold] > b[hold]
            total = a + b
            x = total // 2 + (total & coins[e])
            loads[i], loads[j] = x, total - x
            self.fresh[i[odd]] = self.fresh[j[odd]] = False
            loss = abs(sign) == 2
            self.fresh[i[loss]] = self.fresh[j[loss]] = True
        return coins

    def scalar(self, loads, batches, lo, hi):
        coins = np.zeros(len(lo), dtype=np.uint8)
        for edges, left, right, _, _ in batches:
            for e, i, j in zip(edges, left, right, strict=True):
                a, b = int(loads[i]), int(loads[j])
                if a + b in (1, 3):
                    single = i if a == 1 else j
                    s = b - a
                    cost = (
                        (s * (float(lo[e]) + float(hi[e])) + 2) / 6
                        if self.fresh[single]
                        else 0
                    )
                    if erfc(s * (float(lo[e]) - float(hi[e])) / sqrt(24)) < exp(
                        -max(0, cost)
                    ):
                        a, b = b, a
                    self.fresh[single] = False
                    coins[e] = int(a > b)
                elif a != b:
                    self.fresh[i] = self.fresh[j] = True
                    a = b = 1
                loads[i], loads[j] = a, b
        return coins


def inventory(info, codes):
    """Last local loss vs last odd comparison, without using the allocator."""
    m = reader.layout(info)
    words = codes.astype(int)
    a, b, x, y = (words // q % 3 for q in (27, 9, 3, 1))
    odd = (a + b) % 2 == 1
    birth = abs(a - b) == 2
    index = np.arange(1, words.shape[1] + 1)

    def previous(events):
        return np.maximum.accumulate(
            np.column_stack((np.zeros(len(a), int), events * index)), axis=1
        )

    available = previous(birth) >= previous(odd)
    use = (a == 1) & odd & available[:, :-1]
    left, right = m.pair.T
    i, j = m.slot.T

    def contacts(array, home, slot):
        return array.reshape(m.n, -1, 3)[home, :, slot].T

    if not np.array_equal(
        contacts(words, left, i), contacts(27 * b + 9 * a + 3 * y + x, right, j)
    ):
        raise ValueError("Unmatched transfer")
    first = contacts(use, left, i) | contacts(use, right, j)
    initial = np.asarray(info["initial_loads"])
    final = np.asarray(info["final_loads"])
    unused = int(((final == 1) & available[:, -1]).sum())
    if not (
        int(use.sum()) == int(first.sum())
        and int(first.sum()) + unused
        == int((final == 1).sum())
        == int((initial == 1).sum() + birth.sum())
    ):
        raise ValueError("Broken first use inventory")
    return contacts(words, left, i), first, unused


def verify(info, slot, tape, codes):
    words, first, _ = inventory(info, codes)
    a, b, x = (words // q % 3 for q in (27, 9, 3))
    s = b - a
    odd = abs(s) == 1
    lo, hi = tape["lo"], tape["hi"]
    cost = np.where(first, 1 + s * (hi + lo) / 2, 0)
    margin = tail(s * (lo - hi) / sqrt(24)) - np.exp(-np.maximum(0, cost) / 3)
    if not np.isfinite(margin).all() or np.any(abs(margin[odd]) < 1e-11):
        raise ArithmeticError("Unresolved offer")
    if not np.array_equal((x - a)[odd], np.where(margin < 0, s, 0)[odd]):
        raise ValueError("Wrong first use response")
