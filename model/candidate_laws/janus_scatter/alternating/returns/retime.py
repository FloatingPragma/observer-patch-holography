"""What can a reader who missed transitions still explain?"""

from collections import Counter
from itertools import product

from .race import EXPECTED, qualifies


def fits(turns, tags, reference, limit):
    """Lock the first four readings. Allow repeats and bounded jumps from then on."""
    if tags[:4] != reference[:4] or turns[:4] != "--++":
        return False
    phases = {3}
    for t, turn in enumerate(turns[4:], 4):
        reachable = {(i+d) % 12 for i in phases for d in range(limit+1)}
        phases = {j for j in reachable
                  if "--++"[j % 4] == turn and reference[j % 6] == tags[t % 6]}
        if not phases:
            return False
    return True


def minimum(turns, tags, known):
    choices = (tags,) if known else tuple(tags[:4]+p for p in product((-1, 1), repeat=2))
    return next(d for d in range(12) if any(fits(turns, tags, r, d) for r in choices))


def counts(group):
    return Counter((minimum(EXPECTED[group], t, True), minimum(EXPECTED[group], t, False))
                   for t in product((-1, 1), repeat=6) if qualifies(t[:4]))
