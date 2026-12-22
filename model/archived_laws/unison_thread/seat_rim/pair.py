"""Count the two oriented replies with and without sender labels."""

from collections import Counter
import json
import numpy as np
from math import log, pi

from . import read


def pair(a, axis):
    """Just homes 0 and 294. Orient the second answer later by the arm."""
    slots = a["slots"][5]
    word = a["word"][4]

    def order(h):
        return a["neighbors"][h, np.argsort(read.r.PERM[slots[h]])]

    u = read.at_zero(word[0], order(0))
    v = read.refresh.at294(word[294], order(294))
    x = read.polarity(read.FIRST, u, axis)
    if v:
        y = read.polarity(read.EXTERIOR, v, axis)
    else:
        left, right = a["lo"][1, 0], a["hi"][1, 0]
        read.check(left != right, "fallback tie")
        y = 1 if left > right else -1
    return x, y


def report():
    counts = Counter()
    for _, (m, g, axis, sign, _), a in read.packets():
        x, y = pair(a, axis)
        counts[m, g, sign, x, y] += 1
    result = []
    for m in range(3):

        def table(arms, signs=(-1, 1)):
            return [
                sum(
                    counts[m, g, h, x, (-1 if g else 1) * y]
                    for g in arms
                    for h in signs
                )
                for x in (-1, 1)
                for y in (-1, 1)
            ]

        arms = [0, 1] if m < 2 else [0]
        ordered = table(arms)
        read.check(min(ordered) > 0 and sum(ordered) == 192 * len(arms), "support")
        f = (ordered[1] + ordered[2]) / sum(ordered)
        predicted = 0.5 + (read.stat(m, arms[-1])["b"] - read.stat(m, 0)["b"]) / 4
        result.append(
            dict(
                size=m,
                ordered=ordered,
                by_arm=[table([g]) for g in arms],
                by_sign=[table(arms, [h]) for h in (-1, 1)],
                unordered=[ordered[0], ordered[1] + ordered[2], ordered[3]],
                observed_split=f,
                expected_split=predicted,
                delta_k=(predicted - 0.5) * log(2),
                coefficient=log(2) / (64 * pi),
                named_delta_k=0,
            )
        )
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
