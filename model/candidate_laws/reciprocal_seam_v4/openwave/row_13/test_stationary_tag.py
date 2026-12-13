"""Check the integer witness, local phase comparison and stationary control."""

import json
from itertools import combinations
from math import hypot, pi, sin
from pathlib import Path

import numpy as np

from ...runner import check
from . import stationary_tag as s


def test_witness_without_sector_basis():
    # Use charge words only. The two lowers and four neutral ranks can be
    # anywhere. No information on upper versus vacancy enters this bound.
    records = []
    labels = set()
    for colours in combinations(range(12), 6):
        for lowers in combinations(sorted(set(range(12)) - set(colours)), 2):
            word = [1 if j in colours else -3 if j in lowers else 0 for j in range(12)]
            value = 0
            pairs = []
            q = 0
            for k, (a, b) in enumerate(zip(word, word[1:])):
                if a != b:
                    key = (k, min(a, b), max(a, b), q)
                    labels.add(key)
                    pairs.append((key, 1 if a < b else -1))
                value += 157 * 432 * int(abs(q + a) != abs(q + b))
                q += a
                value += 3200 * q**2
            records.append((value, pairs))
    coeff = dict(zip(sorted(labels), map(int, s.WEIGHTS), strict=True))
    assert len(records) == 13860 and len(coeff) == 185
    assert (
        min(
            n - 675 * sum(coeff[key] * sign for key, sign in pairs)
            for n, pairs in records
        )
        == 518692
    )


def test_bounds_and_rates():
    g = pi / 4
    assert 157 / 200 < g < 0.786
    assert 2 + 1 / sin(1 / 216) < 220
    h = (1 / 6) / sin(1 / 6) + 1 / 3
    assert 2 + h / g + np.sqrt(2) * hypot(g, 1 / 6) / g < 5.2
    assert 44 / 3 + 22 * g < 32
    assert 32 + 11 * (0.786 * 220 + 3.2 * 5.2) < 2120
    assert 6 - 2120 * 0.00118 > 3.482
    data = s.read()
    check(data, json.loads(Path(s.__file__).with_suffix(".json").read_bytes()))
    assert 32 * data["visit_binary"] < 2.665
    assert min(data["tag"]) > 0.834
    x = data["example"]
    assert x["group"] == [0, -3, 1, 0] and x["parked"] == 2
    assert abs(x["orientation"][3] - x["orientation"][2]) < 1e-13
    assert x["quarter"][3] - x["quarter"][2] > 0.01055
    # Infer the next quarter-turn result from two earlier port readings.
    z = complex(x["in_phase"][2] - 0.5, x["quarter"][2] - 0.5)
    assert abs(0.5 + (z * np.exp(8j / 108)).imag - x["quarter"][3]) < 1e-13


def test_stationary_null():
    # A normalized identity on the uniform neutral sector, using the
    # signed transpositions and all five colour directions.
    p = s.p
    data = p.layout()[0]
    price = sum(h.diagonal().mean() for h in p.costs(data))
    expected = 52 / 27 + (pi / 4) * (34 / 3 - 1)
    assert abs(price - expected) < 1e-13 and price > 10
    tags = np.eye(5)
    for j in (0, 2, 4):
        tags = tags @ ((np.eye(5) + p.e.projection()[0][j]) / 2)
    assert abs(np.trace(tags) / 5 - 0.2) < 1e-14
    for _, _, _, _, x, y in s.settings(data):
        assert not set(x).intersection(y) and len(x) == len(set(y))
