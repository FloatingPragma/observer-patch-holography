"""Separate recording at home 213 from gating, scoring and later calibration."""

from fractions import Fraction as Q
import json

import numpy as np
from scipy.stats import binomtest

from . import eight as e, refresh_run as r


def read(words5, order6):
    if words5[1] == 40:
        return None
    if words5[1] == 52:
        e.check(words5[2] in (68, 70), "transfer")
        return 1 if words5[2] == 70 else 3
    e.check(words5[1] == 50, "entry")
    return 0 if order6.index(294) < order6.index(221) else 2


def report(view=r.VIEW):
    out = np.zeros((4, 4), int)
    inside = 0
    hits = []
    unknown = []
    for index, p in e.packets(view, r):
        y = read(p["word"][4, 213], p["lab"][5, 213].tolist())
        # The plan allowed a gate bit from 295. Check a local substitute.
        e.check((y is not None) == (p["word"][4, 295, 0] == 68), "shared gate")
        if y is None:
            inside += 1
            continue
        i = e.labels(p)[0] - 4
        e.check(i in range(4), "gate")
        out[i, y] += 1
        if i == 0:
            e.check((y == 0) == (p["close"][204] < -0.5), "priority")
            (hits if y == 0 else unknown).append(index)
        else:
            e.check(y == i, "false positive")
    a, b = map(int, out[0, [0, 2]])
    ci = binomtest(a, a + b).proportion_ci(confidence_level=0.95)
    return dict(
        seats=e.OUTER,
        local_inside=inside,
        reports=["294 before 221", "kept", "unresolved", "sent to 221"],
        counts=out.tolist(),
        rank=e.rank(out) - 1,
        detection=str(Q(a, a + b)),
        interval=[ci.low, ci.high],
        relative_information=[str(Q(a, a + 2 * b)), "1", "1"],
        hit_indices=hits,
        unresolved_at_294=unknown,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
