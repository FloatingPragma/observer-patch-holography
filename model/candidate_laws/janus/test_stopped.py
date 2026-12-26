"""Two full-law probes and an exhaustive finite check of the stopped-book proof."""

from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

import pytest

from . import stopped

RECEIPTS = json.loads(Path(__file__).with_name("stopped.json").read_text())


@pytest.mark.parametrize("level", [0, 1])
def test_control(level):
    receipt = RECEIPTS[level]
    assert receipt["level"] == level
    assert min(receipt["counts"]) > 0
    assert sum(receipt["counts"]) == receipt["size"] == 256
    stopped.release(level, receipt["start"])
    early, late = Counter(), Counter()
    for x, u, v in product(range(2), repeat=3):
        y = u ^ v
        early[x, y, u, u] += 1
        late[x, y, (u, v)[x], u] += 1

    def score(pairs):
        return sum(n*(-1)**(a+b+x*y) for (x, y, a, b), n in pairs.items())/2

    assert (score(early), score(late)) == (2, 4)
    # A printout retaining just the setting and answer hides the disclosure.
    for pairs in (early, late):
        for x, y, bit in product(range(2), repeat=3):
            assert sum(pairs[x, y, bit, b] for b in range(2)) == 1
            assert sum(pairs[x, y, a, bit] for a in range(2)) == 1


def cuts(order, fixed=0, bits=0):
    """All stopping trees in a given reveal order, leaves as bit cylinders."""
    yield [(fixed, bits)]
    if order:
        first, *rest = order
        for left, right in product(cuts(rest, fixed+first, bits),
                                   cuts(rest, fixed+first, bits+first)):
            yield left+right


def test_stopping_trees():
    # Three independent, biased coordinates. Check all stop trees, including
    # empty and full stops, in every relative order. No numerical rank test.
    weights = [2**word.bit_count() for word in range(8)]

    def mass(fixed, bits):
        return sum(w for word, w in enumerate(weights) if word & fixed == bits)

    def check(left, right):
        def row(mask, bits):
            return [mass(mask | r, bits | v) if not ((bits ^ v) & mask & r) else 0
                    for r, v in right]

        prior, seen = [], set()
        for mask, bits in left:
            counts = row(mask, bits)
            assert sum(counts) == mass(mask, bits)
            j = next(i for i, count in enumerate(counts) if count)
            if j in seen:
                # The earlier leaf sharing the deepest compatible transcript
                # is either at this same depth or has a nonterminal ancestor.
                old = next(v for m, v in prior if row(m, v)[j])
                prefix = old & mask
                restricted = row(mask, prefix)
                assert [v*sum(counts) for v in restricted] == [
                    v*sum(restricted) for v in counts]
                descendants = [(m, v) for m, v in prior if v & mask == prefix]
                assert all(m & mask == mask for m, _ in descendants)
                assert sum(mass(m, v) for m, v in descendants) == sum(restricted)
            else:
                # A nonzero pivot in a column missing from every earlier row.
                assert counts[j] > 0
            seen.update(i for i, count in enumerate(counts) if count)
            prior.append((mask, bits))

    def trees(order):
        return [sorted(leaves, key=lambda a: -a[0].bit_count()) for leaves in cuts(order)]

    count = 0
    for order in permutations((1, 2, 4)):
        for left, right in product(trees((1, 2, 4)), trees(order)):
            check(left, right)
            count += 1
    assert count == 4056
