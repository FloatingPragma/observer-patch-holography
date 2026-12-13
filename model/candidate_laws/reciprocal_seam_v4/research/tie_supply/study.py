"""Sharp, mixed and coherent label-independent reserves on the ten-seat path."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from math import prod

from ..tie_code.study import move, patterns, prefix, signed, source
from ..work.rule import exchange

BASE = 64


def bills(word, h):
    """Vacancy enters from either end. Verify every outward step and inverse."""
    f = prefix(word)
    out = []
    for left in (True, False):
        bill = [0]
        for j, label in enumerate(word):
            a, b = (0, label) if left else (label, 0)
            old, new = (
                (h + f[j], h + f[j + 1])
                if left
                else (h + f[-1] - f[j], h + f[-1] - f[j + 1])
            )
            t = exchange(a, b, old, BASE)
            assert t.admitted and t.term.flux == new
            inv = exchange(b, a, new, t.reserve)
            assert inv.admitted and inv.term.flux == old and inv.reserve == BASE
            bill.append(bill[-1] + BASE - t.reserve)
        out.append(bill)
    paired = [F(a + b, 2) for a, b in zip(*out, strict=True)]
    assert paired == [q * (q - f[-1]) for q in f]
    return paired


def shifts(words, h):
    """Initial electric price differences on the weighted camera neighbours."""
    marks = {w: tuple((h + f) ** 2 for f in prefix(w)[1:]) for w in words}
    changes = Counter()
    for w in words:
        for i, j in combinations(range(9), 2):
            t = list(w)
            t[i], t[j] = t[j], t[i]
            t = tuple(t)
            if t != w and t in words:
                changes[
                    tuple(x - y for x, y in zip(marks[w], marks[t], strict=True))
                ] += 1
    assert sum(changes.values()) == 648
    return changes


def score(changes, width, quarter_turns=0):
    """Real sign quadrature. Two-pointer lengths equal the untilted value."""
    return F(
        sum(
            n
            * prod(max(0, width - abs(x)) for x in d)
            * (1, 0, -1, 0)[quarter_turns * sum(d) % 4]
            for d, n in changes.items()
        ),
        81 * width**9,
    )


def first_width(changes):
    lo, hi = 1, 1024
    assert score(changes, lo) <= 7 < score(changes, hi)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if score(changes, mid) > 7:
            hi = mid
        else:
            lo = mid
    return hi


def trial(p, h):
    words = patterns(p)
    means = [F(0)] * 10
    initial = F(0)
    for word, v in words.items():
        mass = F(v * v, 162)
        initial += mass * sum((h + q) ** 2 for q in prefix(word)[1:])
        for k, bill in enumerate(bills(word, h)):
            means[k] += mass * bill

    def work(n):
        # k crossings leave the right-start vacancy at seat 9-k.
        law = move((True,) * 9, n)[::-1]
        return str(sum(a * b for a, b in zip(law, means, strict=True)) / 18)

    d = shifts(words, h)
    return dict(
        initial_active_squares=str(initial),
        initial_with_leg_and_closing=str(initial + 9 * p + h * h),
        paired_debit_eighteenths=list(map(str, means)),
        work={k: work(k) for k in [1, 3, 15]},
        sharp=str(score(d, 1)),
        first_above_seven=first_width(d),
        flat_1024=float(score(d, 1024)),
        tilted_real_1024=float(score(d, 1024, 1)),
    )


def run():
    chart, _ = source()
    for p in (0, 1):
        words = signed(p)
        assert all(a == words[w[::-1]] for w, a in words.items())
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        rim=chart["rim"],
        companion=chart["leg"],
        trials={
            h: {name: trial(p, h) for p, name in enumerate(("N", "P"))} for h in (0, -2)
        },
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
