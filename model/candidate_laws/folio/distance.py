"""Bound the projected distance from tab 5 to tab 9 on all allowed cuts.

The witnesses supply trial increments and multipliers, scaled by 10**9.
The observer supplies every count. Arithmetic is exact through rounding.
"""

from fractions import Fraction
import json
from math import ceil, floor
from pathlib import Path


_SCALE = 10**9
_COSTS = ("Y", "W", "unit")


def _rows(visits, start, end):
    # Allow each remote holder to choose its own pair of prefix lengths.
    # This enlargement includes every pair of globally compatible cuts.
    rows = [[] for _ in range(5)]
    for i in range(12, 960):
        t = i % 12 - 5
        if not 0 <= t < 5:
            continue
        options = []
        for a in range(start[0][i], start[1][i] + 1):
            for b in range(max(a, end[0][i]), end[1][i] + 1):
                left = right = pairs = words = 0
                for dest, _, y, w in visits[i][a:b]:
                    delta = dest % 12 - i % 12
                    if abs(delta) > 1 or not 1 <= y <= w:
                        raise ValueError("Invalid Folio visit")
                    # Omit only the exterior increments. Keep the full cost.
                    left += delta == -1 and t > 0
                    right += delta == 1 and t < 4
                    pairs += y
                    words += w
                options.append((left, right, pairs, words, b - a))
        if not options:
            raise ValueError("No ordered pair of endpoints")
        rows[t].append(options)
    return rows


def _interval(rows, witness, cost):
    g, k = witness["g"], witness["k"]
    if len(g) != 4 or len(k) != 5 or any(type(n) is not int or n < 0 for n in g + k):
        raise ValueError("Invalid distance witness")

    # A feasible common choice of the four gaps bounds the optimum below.
    # Each row has reference pitch 1/2, giving the factor of four.
    gaps = [0, *g, 0]
    for t, row in enumerate(rows):
        worst = sum(
            max(
                4 * (v[0] * gaps[t] ** 2 + v[1] * gaps[t + 1] ** 2)
                - v[cost] * _SCALE**2
                for v in options
            )
            for options in row
        )
        if worst > 0:
            raise ValueError(f"Infeasible distance witness at tab {t + 5}")
    lower = Fraction(sum(g), _SCALE)

    # For any gap x use 2x <= a*x*x + 1/a. Here a is its total
    # coefficient in the sum of the five rows weighted by k / _SCALE.
    # Bound 1/a by the line through its two endpoint values. This lets
    # each holder maximize its own contribution to the resulting bound.
    upper = Fraction(0)
    slopes = [Fraction(0)]
    for i in range(4):
        terms = [
            [k[t] * v[side] for v in options]
            for t, side in ((i, 1), (i + 1, 0))
            for options in rows[t]
        ]
        lo, hi = sum(map(min, terms)), sum(map(max, terms))
        if lo <= 0:
            raise ValueError(f"No positive weight for gap {i + 5}")
        upper += Fraction(_SCALE, lo) + Fraction(_SCALE, hi)
        slopes.append(Fraction(_SCALE, lo * hi))
    slopes.append(Fraction(0))
    for t, row in enumerate(rows):
        for options in row:
            upper += k[t] * max(
                Fraction(v[cost], 4 * _SCALE) - slopes[t] * v[0] - slopes[t + 1] * v[1]
                for v in options
            )
    upper /= 2
    if lower > upper:
        raise ArithmeticError("Inconsistent distance bounds")
    return [floor(lower * 1000), ceil(upper * 1000)]


def bounds(seed, visits, cuts):
    """Return outward bounds in thousandths for the opening–12 and 12–24 windows.

    Use oriented (destination, first mask, double approvals, words) visits.
    Each cut holds lower and upper counts of completed visits at each holder.
    """
    witnesses = json.loads(Path(__file__).with_name("bounds.json").read_text())
    if str(seed) not in witnesses:
        raise ValueError("No registered Folio distance witnesses for this seed")
    if len(visits) != 960 or len(cuts) != 3:
        raise ValueError("Expected three L1 registrations")
    for lo, hi in cuts:
        if any(
            not 0 <= a <= b <= len(history)
            for a, b, history in zip(lo, hi, visits, strict=True)
        ):
            raise ValueError("Invalid visit count at a cut")
    result = {name: [] for name in _COSTS}
    for j, (start, end) in enumerate(zip(cuts, cuts[1:])):
        rows = _rows(visits, start, end)
        for cost, name in enumerate(_COSTS, 2):
            trial = witnesses[str(seed)][name][j]
            result[name].append(_interval(rows, trial, cost))
    return result
