"""Unknown nonadaptive recording dates on the 352 paired releases."""

import json
from fractions import Fraction as F
from itertools import islice
from math import ceil

from . import pair_age as dates
from . import pair_sites, pair_window

UNIT = 10**9
E = dates.EPS[dates.N]


def gap(first, second):
    """A lower bound on the increase at 103 for ANY nonempty copy set."""
    p, y = F(first, dates.N), F(second, dates.N)
    t = 1 - (y + E) / (2 * (p - E))
    u = 1 - (y - E) / (2 * (p + E))
    a = 2 * (p - E) / (1 + u)
    b = min(1, 2 * (p + E) / (1 + t))
    assert 0 < t <= u < F(1, 125) and F(99, 100) < a <= b
    cosine = F(9999, 10000)
    assert 1 - u * u > cosine**2

    def lower(k):
        return 1 - k * k * u * u / (1 + cosine)

    return min(1 - b + a * t * lower(102), 2 * a * t * cosine * lower(101))


def trial(x, y):
    # Calibrate using just visits one and two at the first holder.
    first, second, ref = x[4:7]
    g = gap(first, second)
    assert g > 0
    table = list(islice(dates.intervals(first, second), 104))
    floor, ceiling = [F(r, dates.S) for r in table[103]]
    observed = F(y, dates.N)
    blind = (observed + E - floor) / g
    matched = (observed + 2 * E - F(ref, dates.N)) / g
    assert 0 <= blind < 1 and 0 <= matched < 1
    # At 101 keep both outcomes, condition a second record at 102 on one.
    v, h = [F(r, dates.S) for r in table[101]]
    p = F(second, dates.N)
    assert F(49, 100) < F(first, dates.N) - E < F(first, dates.N) + E < F(51, 100)
    # For reversal prob in [.49,.51], twice-recorded reversal is in [.4998,.5].
    same_upper = (1 - v) / 2 + h * (1 - p + E)
    reversed_lower = (1 - h) * (p - E) + v / 2
    assert same_upper < floor <= ceiling < reversed_lower
    return [g, blind, matched, min(floor - same_upper, reversed_lower - ceiling)]


def report():
    at = dates.STOPS.index(103)
    assert dates.SIZES[at] == dates.N == pair_window.N
    groups = {1: [], 3: [], 4: []}
    for x, y, site in zip(
        pair_window.samples(), dates.samples(), pair_sites.cases(), strict=True
    ):
        assert x[:2] == y[:2] == site["homes"] and x[2:4] == site["charges"]
        result = trial(x, y[2 + at])
        groups[abs(x[2] - x[3])].append(result)

    def summary(rows):
        bound, blind, matched, adaptive = zip(*rows, strict=True)
        return [
            len(rows),
            int(min(bound) * UNIT),
            ceil(max(blind) * UNIT),
            ceil(max(matched) * UNIT),
            int(min(adaptive) * UNIT),
        ]

    return {
        "manifest": pair_window.stream.PIN,
        "bank": pair_window.BANK,
        "stop": 103,
        "trials": dates.N,
        "unit": UNIT,
        "error": int(E * UNIT),
        "columns": [
            "pairs",
            "gap_lower",
            "fraction_upper",
            "matched_fraction_upper",
            "adaptive_margin_lower",
        ],
        "charges": {str(k): summary(rows) for k, rows in groups.items()},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
