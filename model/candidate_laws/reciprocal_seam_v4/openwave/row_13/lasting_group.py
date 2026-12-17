"""A colour comparison across a fractional electric cut on the released nine."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from .moving_ten import SOURCE, route

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**8
CAP = 87 * UNIT // 100


def chains():
    """Input and output have three consecutive positives on each side."""
    for left, right, gap in product((-1, 1), (-1, 1), range(-5, 7)):
        walls = [(True, True)] if gap == 6 else [(True, False), (False, True)]
        cells = [(i, j) for i in range(6) for j in range(6) if i <= gap + j]
        index = {p: k for k, p in enumerate(cells)}
        for lo, hi in walls:
            a = np.zeros((len(cells), len(cells)), dtype=object)
            for col, (i, j) in enumerate(cells):
                for di, dj in product((0, left), (0, right)):
                    x, y = i + di, j + dj
                    if (x, y) not in index:
                        continue
                    # Drop both inner stay factors whenever the triples touch.
                    inner = int(max(i - j, x - y) < gap)
                    stay = (10000, 7100, 5041)
                    u = 3540 if di else stay[inner + int(i != 0 or not lo)]
                    v = 3540 if dj else stay[inner + int(j != 5 or not hi)]
                    a[index[x, y], col] = u * v
            yield a


def bound(a):
    gram = a.T @ a
    v = np.ones(len(a), dtype=object)
    for steps in range(1, 65):
        w = gram @ v
        if all(w < CAP**2 * v):
            return steps
        v = w
    raise ArithmeticError("No positive-vector certificate")


def report():
    holders, phases = route()
    rounds = [bound(a) for a in chains()]
    hit = (1 - F(CAP, UNIT)) / 2
    return {
        "manifest": json.loads(SOURCE.read_bytes())["manifest"],
        "front_gap_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "first_last_mobile": [holders[0], holders[-1]],
        "return_writes": 1 + max(phases),
        "comparison_blocks": len(rounds),
        "max_iterations": max(rounds),
        "miss_return_norm_below": str(F(CAP, UNIT)),
        "spacer_probability_above": str(hit),
        "wrong_sum_ideal": 0,
        "wrong_sum_after_copy": "2/3",
        "separable_spacer_wrong_sum_above": str(hit * F(2, 3)),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
