"""Minimax Shannon slope on deterministic reports of three sharp bits."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
WORDS = tuple(product(range(2), repeat=3))  # Lower indicators A,D,B.
AXES = tuple(combinations(range(3), 2))


def partitions(mask):
    """Choose the bin containing the least remaining word, then recurse."""
    if not mask:
        yield ()
        return
    first = mask & -mask
    rest = mask ^ first
    s = rest
    while True:
        yield from ((first | s, *tail) for tail in partitions(rest ^ s))
        if not s:
            break
        s = (s - 1) & rest


def members(block):
    return tuple(w for i, w in enumerate(WORDS) if block >> i & 1)


def factors(block):
    """The bin's factors in exp(4 H') at the uniform reference."""
    words = members(block)
    return tuple(
        F(len(words)) ** sum(1 if w[i] != w[j] else -1 for w in words) for i, j in AXES
    )


def report():
    table = {b: factors(b) for b in range(1, 256)}
    fixed = {b for b in table if len({sum(w) for w in members(b)}) == 1}
    counts = dict(all=0, charge_preserving=0, exact=0)
    best = None
    winners = []
    for blocks in partitions(255):
        ratios = [prod(table[b][i] for b in blocks) for i in range(3)]
        cost = max(max(ratios) / 16, 16 / min(ratios))
        keeps = fixed.issuperset(blocks)
        counts["all"] += 1
        counts["charge_preserving"] += keeps
        counts["exact"] += cost == 1
        if best is None or cost < best:
            best, winners = cost, []
        if cost == best:
            winners.append(
                {
                    "bins": [
                        " ".join("".join(map(str, w)) for w in members(b))
                        for b in blocks
                    ],
                    "charge_preserving": keeps,
                    "exp_four_slopes": list(map(str, ratios)),
                }
            )
    return {
        "lower_indicators": "ADB",
        "axes": ["AD", "AB", "DB"],
        "counts": counts,
        "exp_four_target": 16,
        "exp_four_minimax_error": str(best),
        "minimizers": winners,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
