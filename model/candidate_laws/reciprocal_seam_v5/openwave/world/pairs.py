"""Three cut readings from two full pair tables and two further coincidences."""

from functools import lru_cache
from itertools import combinations
from math import isfinite
from numbers import Rational
from operator import itemgetter


@lru_cache(maxsize=2)
def support(arm):
    """All allowed (E3,E4,E5) in thirds, from the inventory alone."""
    if arm not in ("N", "P"):
        raise ValueError("Choose N or P")
    neutral = 1 if arm == "N" else 2
    sites = set(range(9))
    triples = set()
    for upper in combinations(sorted(sites), neutral):
        for lower in combinations(sorted(sites.difference(upper)), 3 - neutral):
            word = [0 if i in upper else -3 if i in lower else 1 for i in range(9)]
            triples.add(tuple(sum(word[:i]) for i in (4, 5, 6)))
    return tuple(sorted(triples))


def recover(arm, lm, lr, mr01, mr12):
    """Recover a common nonnegative table. Missing LM or LR cells count as zero.

    Inputs use one scale, including unnormalized counts. Reject conflicting
    data, allowing floating-point roundoff only. Never clip or renormalize.
    """
    triples = support(arm)
    equations = []
    for read, table in ((itemgetter(0, 1), lm), (itemgetter(0, 2), lr)):
        pairs = {read(t) for t in triples}
        if any(v != 0 for k, v in table.items() if k not in pairs):
            raise ValueError("Pair outside inventory")
        for pair in sorted(pairs):
            equations.append(
                ([t for t in triples if read(t) == pair], table.get(pair, 0))
            )
    for pair, rate in (((0, 1), mr01), ((1, 2), mr12)):
        equations.append(([t for t in triples if t[1:] == pair], rate))

    measured = [value for _, value in equations]
    if any(
        v < 0 or (not isinstance(v, Rational) and not isfinite(v)) for v in measured
    ):
        raise ValueError("Invalid pair rate")
    exact = all(isinstance(v, Rational) for v in measured)
    tol = 0 if exact else 1e-12 * max(measured)
    out = {}
    while len(out) < len(triples):
        for group, value in equations:
            missing = [t for t in group if t not in out]
            if len(missing) == 1:
                out[missing[0]] = value - sum(out.get(t, 0) for t in group)
                break
        else:
            raise ArithmeticError("Incomplete pair design")
    if any(v < -tol for v in out.values()) or any(
        abs(value - sum(out[t] for t in group)) > tol for group, value in equations
    ):
        raise ValueError("Inconsistent pair readings")
    return {t: out[t] for t in triples}
