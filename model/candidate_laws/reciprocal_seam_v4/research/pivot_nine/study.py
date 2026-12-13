"""A bare pivot sweep on the enrolled open path. No field phases or work guards."""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache

from ..pivot_gate.circuit import Word, circuit, transfer, Q
from ..tie_code.path import path, patterns, prefix


@cache
def two(w):
    y = transfer(w)
    assert circuit(w) == {w: (1 - 1j) / 2, y: (1 + 1j) / 2}
    return y


def trial(p, size=456):
    charges = Counter()
    for word, amp in patterns(p).items():
        a, b = word[-2:]
        q = prefix(word)
        hold = 4 + p
        assert q[-1] + Q[hold] == 0
        f, g = q[-2:]
        for j in range(7, size - 2):
            w = Word(a, b, 0, f, g)
            y = two(w)
            assert y == Word(0, b, a, q[7], q[7] + Q[b])
            # If a single visit left w in place the next middle is vacant.
            frozen = Word(b, 0, 0, g, g)
            assert circuit(frozen) == {frozen: 1}
            a, b = y.middle, y.right
            f = y.g
        assert (a, b) == word[-2:][:: -1 if (size - 9) % 2 else 1]
        assert f == q[7] + Q[a] and g - f == Q[b]
        charges[g - q[7]] += F(amp**2, 162)
    return dict(charges)


def law(steps, visits):
    if visits == 2:
        return {steps: F(1)}
    if visits != 1:
        raise ValueError("Use one or two pivots")
    return {k: F(1, 2 ** min(steps, k + 1)) for k in range(steps + 1)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    sites, leg = path(parser.parse_args().mounted)
    print(sites[:9], sites[-2:], leg)
    for p in (0, 1):
        print(("N", "P")[p], trial(p, len(sites)))
    for count in (1, 2):
        v = law(len(sites) - 9, count)
        print(count, "visits, total", sum(v.values()), "arrival", v[len(sites) - 9])
