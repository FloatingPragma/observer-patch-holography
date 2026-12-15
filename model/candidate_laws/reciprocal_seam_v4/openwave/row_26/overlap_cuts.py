"""Which common additive colour totals admit a positive geometric cut?

The full classification is finite even for infinite abelian groups.
Everything needed to decide the inequalities uses integer arithmetic.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import log, prod
from pathlib import Path
import json

OUT = Path(__file__).with_suffix(".json")
COLOURS = ((0, 0), (1, 0), (0, 1))


def totals(k):
    return tuple(
        (word.count(1), word.count(2))
        for word in combinations_with_replacement(range(3), k)
    )


TEN = tuple(sorted(totals(3)))
SIX = totals(2)
# Two zero weights and the six roots, shifted by the determinant (1,1).
EIGHT = ((1, 1),) * 2 + tuple(
    (1 + x - u, 1 + y - v) for x, y in COLOURS for u, v in COLOURS if (x, y) != (u, v)
)


def profiles():
    """Collect patterns by kernels in Z² with ranks zero, one or two."""
    seen = {}

    def add(key):
        sums = list(map(key, TEN))
        pattern = tuple(sums.index(x) for x in sums)
        ranks = tuple(
            tuple(sorted(Counter(map(key, terms)).values()))
            for terms in (COLOURS, SIX, EIGHT, TEN)
        )
        saved = seen.setdefault(pattern, ranks)
        assert saved == ranks

    add(lambda point: point)
    for (x, y), (u, v) in combinations(TEN, 2):
        a, b = u - x, v - y
        # Quotient by a single generator. TEN is in lexicographic order.
        assert a > 0 or a == 0 and b > 0

        def line(point, a=a, b=b):
            i, j = point
            n = i // a if a else j // b
            return i - n * a, j - n * b

        add(line)
    for a in range(1, 10):
        for b in range(1, 9 // a + 1):
            for shift in range(a):

                def finite(point, a=a, b=b, shift=shift):
                    i, j = point
                    return (i - shift * (j // b)) % a, j % b

                add(finite)
    return seen


def multiplicities(ranks):
    return prod(j**j for j in ranks)


def tests(ranks):
    """exp(−27 times cut margin), exp(20 times hidden slope per Δp10)."""
    a, b, c, d = map(multiplicities, ranks)
    return Fraction(a**3 * c**2 * d, b**6), Fraction(d**2, c**5)


def report():
    seen = profiles()
    rows = []
    for ranks, count in sorted(Counter(seen.values()).items()):
        inverse, drive = tests(ranks)
        rows.append(
            dict(
                ranks_3_6_8_10=ranks,
                patterns=count,
                inverse_margin_factor=str(inverse),
                drive_factor=str(drive),
                overlap_margin_nats=round(-log(inverse) / 27, 12),
                edge_slope_per_symmetric_weight=round(log(drive) / 20, 12),
            )
        )
    return dict(
        scope="One common additive total per side on the uniform nine-holder singlet triples.",
        patterns=len(seen),
        profiles=len(rows),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
