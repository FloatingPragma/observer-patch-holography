"""The smallest perfectly shared local score for both entropy directions."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import log
from pathlib import Path

import numpy as np

from . import two_units as u

OUT = Path(__file__).with_suffix(".json")
n = u.n
PROBS = np.array([10, 16, 1]) / 27
SCORES = np.array([log(2) + 0.3 * log(3), 0.5 * log(2) + 0.375 * log(3), 0])
PATTERNS = np.array([2 * log(2), 2 * log(2) / 3 + log(3) / 2, 0])
UNIT_SLOPES = np.array([[5, -4, -1], [-20 / 3, 40 / 3, -20 / 3]]) / 3


def swap_sum(names):
    return sum(n.swap(a + b) for a, b in combinations(names, 2))


def sectors(region):
    """The two separately measured spectral projections in the determinant basis."""
    inside = swap_sum(region)
    outside = swap_sum("".join(x for x in n.LABELS if x not in region))
    assert np.array_equal(inside, outside)
    assert np.array_equal(inside @ inside @ inside, 9 * inside)
    return [
        inside @ inside + 3 * inside,
        18 * n.EYE - 2 * inside @ inside,
        inside @ inside - 3 * inside,
    ]


def binary(i, j, k):
    """Ranks in the 10,8,1 paired factors, affine gain allowed."""
    s, m, a = Q(i, 10), Q(j, 8), Q(k)
    return (5 * s - 4 * m - a) / 3, (-20 * s + 40 * m - 20 * a) / 9


def best_gain(x, y):
    # min_g max(|gx-ln2|,|gy-ln3|). Dual witness (y,-x).
    if x == 0 and y == 0:
        return log(3), 0.0
    xx, yy = float(x), float(y)
    if abs(x) >= abs(y):
        g = (log(2) + np.sign(x * y) * log(3)) / (xx + np.sign(x * y) * yy)
    else:
        g = (log(3) + np.sign(x * y) * log(2)) / (yy + np.sign(x * y) * xx)
    e = abs(yy * log(2) - xx * log(3)) / (abs(xx) + abs(yy))
    assert abs(max(abs(g * xx - log(2)), abs(g * yy - log(3))) - e) < 1e-12
    return float(e), float(g)


def report():
    ranks = {}
    for end in n.REGIONS:
        p = sectors(end)
        ranks[end] = [int(x.trace()) // 18 for x in p]
    errors = []
    for v in product(range(11), range(9), range(2)):
        err, gain = best_gain(*binary(*v))
        errors.append((err, v, gain))
    err = min(t[0] for t in errors)
    winners = [list(v) for e, v, _ in errors if e < err + 1e-14]

    def moments(s, p):
        return dict(mean=float(p @ s), variance=float(p @ ((s - p @ s) ** 2)))

    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders=json.loads(n.OUT.read_bytes())["holders"],
        shared_swap_sums=[3, 0, -3],
        singlet_ranks=ranks,
        sector_means=SCORES.tolist(),
        sector_blank=moments(SCORES, PROBS),
        name_pattern_means=PATTERNS.tolist(),
        pattern_blank=moments(PATTERNS, np.array([3, 18, 6]) / 27),
        binary=dict(
            choices=len(errors),
            optimal_ranks=winners,
            max_error=err,
            per_drive=err * float(u.STRENGTH),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
