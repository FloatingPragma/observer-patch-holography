"""Audit the location reader and its limits using just the public chart."""

from itertools import combinations
import json
from math import log2, sqrt

import pytest

from ..janus_carry.trial import neighbours
from . import search


def rank(rows):
    basis = {}
    for value in rows:
        while value:
            i = value.bit_length()-1
            if i not in basis:
                basis[i] = value
                break
            value ^= basis[i]
    return len(basis)


def test_capacity():
    p, q = search.END
    j = sum(a*log2(2*a/(a+b)) + b*log2(2*b/(a+b)) for a, b in zip(p, q))/2
    assert 0.02254 < j < 0.02255
    for level, length, dimension in ((0, 5, 14), (1, 11, 68)):
        rows = search.responses(neighbours(level), length)
        assert rank(rows[0]) == rank(sum(rows, [])) == dimension
        assert all(r and r.bit_count() % 2 == 0 for row in rows for r in row)
        error = 1 - (j * len(rows[0]) * length + 1)/dimension
        assert error > (0.76, 0.69)[level]


def test_distinct_starts():
    for level, cutoff, minimum in ((0, 3, 11), (1, 7, 108)):
        near = neighbours(level)
        bits = [x for word in search.responses(near, cutoff) for x in word[1:]]
        words = [
            sum(((mask >> h) & 1) << j for j, mask in enumerate(bits))
            for h in range(len(near)+1)
        ]
        assert min((a ^ b).bit_count() for a, b in combinations(words, 2)) == minimum
        rho = sum(sqrt(p*q) for p, q in zip(*search.PATH))
        if level == 1:
            worst = max(sum(rho**((a ^ b).bit_count()) for b in words if a != b) for a in words)
            assert worst * 2**(1e-10 / 2) < 9.17e-8


@pytest.mark.parametrize("level", [0, 1])
def test_location(level):
    observed = search.collect(level)
    reference = json.loads(search.RECORD.read_text(encoding="utf-8"))[level]
    for current, saved in zip(observed["scores"], reference["scores"], strict=True):
        assert current.pop("gain_bits") == pytest.approx(saved.pop("gain_bits"), abs=2e-6)
        assert sum(current.values()) == observed["count"]
    assert observed == reference
