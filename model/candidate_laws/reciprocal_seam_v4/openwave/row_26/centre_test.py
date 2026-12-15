"""Colour-centre refinements measured on the six-holder singlet calibrations."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import prod
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def ranks(values):
    return sorted(Counter(values).values())


def sectors(q, modulus):
    """A common additive mark on all cuts, restricted to each representation."""
    even = ranks((x + y) % modulus for x, y in combinations_with_replacement(q, 2))
    odd = ranks((x + y) % modulus for x, y in combinations(q, 2))
    octet = ranks([0, 0] + [(x - y) % modulus for x, y in permutations(q, 2)])
    return even, odd, octet


def matches(even, odd, octet):
    # exp(8 D8) exp(12 D3) = exp(12 D6), Dn=mean log remaining dimension.
    def power(sizes):
        return prod(d**d for d in sizes)

    return power(octet) * power(odd) ** 4 == power(even) ** 2


def classify():
    # Exhaust the possible equality patterns of doubles and midpoints.
    for k, q in [
        (1, (0, 0, 0)),
        (2, (0, 0, 1)),
        (3, (0, 0, 1)),
        (7, (0, 1, 3)),
        (5, (0, 1, 2)),
        (3, (0, 1, 2)),
        (6, (0, 1, 3)),
        (4, (0, 1, 2)),
    ]:
        sizes = sectors(q, k)
        yield dict(marks=list(q), modulus=k, ranks=sizes, matches=matches(*sizes))
    # Three distinct marks with all differences of order two.
    sizes = ([1, 1, 1, 3], [1, 1, 1], [2, 2, 2, 2])
    yield dict(
        marks=["00", "01", "10"],
        modulus="two independent bits",
        ranks=sizes,
        matches=matches(*sizes),
    )


def partitions(n, start=1):
    if not n:
        yield ()
    for d in range(start, n + 1):
        for rest in partitions(n - d, d):
            yield (d, *rest)


def nested():
    # For an irreducible colour action the odd pair also stays irreducible.
    # A doublet plus a line leaves both a line and a doublet in the even pair.
    passing = [
        (e, o, h)
        for e in partitions(6)
        for o in partitions(3)
        for h in partitions(8)
        if max(h) > 1 and matches(e, o, h)
    ]
    whole = [row for row in passing if row[1] == (3,)]
    split = [row for row in passing if row[1] == (1, 2) and {1, 2}.issubset(row[0])]
    return dict(
        odd_irreducible=whole,
        doublet_and_line=split,
        triple_count_ranks=sectors((0, 0, 1), 3)[2],
    )


def report():
    raw = OUT.with_name("area_anchor.json").read_bytes()
    a = json.loads(raw)
    first, second = [F(a[name]["012"]["repeat_change"]) for name in ("steady", "held")]
    dp = [-4 * first / 3, -4 * second / 3, F(1, 34) * (1 - F(1, 9))]
    return dict(
        scope="Separate regional colour registers. No calibrated proper area or volume.",
        chart=a["chart"],
        anchor_sha256=sha256(raw).hexdigest(),
        cases=list(classify()),
        nested=nested(),
        determinant_slopes=list(map(str, dp)),
        required_area_ratios_if_all_volumes_fixed=[str(d / dp[0]) for d in dp[1:]],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
