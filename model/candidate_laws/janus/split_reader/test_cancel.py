"""Replay the disclosed experiment and test the proposed integer sampler."""

from itertools import combinations, product
import json
from pathlib import Path

import pytest

from .. import law, network
from .blind import ANCHORS, calibrate, completions, interval, score
from .cancel import opening, sample, weights

HERE = Path(__file__).parent
FORECAST = json.loads((HERE / "forecast.json").read_text())
DIST = tuple(map(tuple, FORECAST["table"]))


def test_frozen_rows_and_negative_control():
    assert FORECAST["two_rows"] == [8, 8, 8]
    rows = {i: DIST[i] for i in ANCHORS}
    assert completions(DIST, ANCHORS, rows) == {DIST}
    for pair in combinations(ANCHORS, 2):
        assert len(completions(DIST, pair, rows)) == 8
    # In a masked sample no unseen row can be invented.
    with pytest.raises(ValueError, match="Missing"):
        calibrate(DIST, [[[(0, 1)]*3]])
    held = json.loads((HERE / "results.json").read_text())
    n, total = 0, 0
    for i, j, d, m, value in held["rows"]:
        assert m > 0 and DIST[i][j] == d
        assert i in FORECAST["withheld"] and j in FORECAST["withheld"]
        if d in (0, 6):
            assert value == (m if d == 0 else -m)
            continue
        corrected = value if d == 2 else -value
        a, b = interval(m, corrected)
        assert 0 < a < 1 / 5**0.5 < b
        n += m
        total += corrected
    # Reconstitute the signed pairs from their sufficient statistics.
    # Change every unused page to a question outside the test.
    def triples(rows, score_slot):
        for row in rows:
            i, j, n, value = row[0], row[1], row[-2], row[-1]
            assert abs(value) <= n and (n+value) % 2 == 0
            for k in range(n):
                observed = [(j, 1), (i, 1 if k < (n+value)//2 else -1)]
                yield [(0, -1), *observed] if score_slot else [*observed, (5, -1)]

    # The book digest is verified from the original full files in verify.py.
    assert score(FORECAST, [triples(held["rows"], True)]) == {
        key: value for key, value in held.items() if key != "digest"
    }
    seen = calibrate(DIST, [triples(FORECAST["calibration"], False)])
    assert seen["table"] == DIST and seen["withheld"] == FORECAST["withheld"]
    assert seen["calibration"] == FORECAST["calibration"]
    assert len({(i, j) for i, j, *_ in held["rows"]}) == len(held["rows"]) == 21
    assert held["pooled"] == [n, total] == [7008, 3160]
    assert held["unchanged"] == 4 and held["swapped"] == -972
    a, b = interval(n, total)
    assert 1/3 < a < 1 / 5**0.5 < b


def test_recovered_signs_and_integer_cancellation():
    from .cancel import local_table

    assert local_table() == DIST
    for i, j in product(range(12), repeat=2):
        assert network.side(i, j) == (1 if DIST[i][j] < 3 else -1)
    for j in range(12):
        a = b = 1
        for depth in range(10):
            assert weights(DIST, j, depth) == tuple(
                a if d in (0, 6) else b for d in DIST[j])
            a, b = 2*(a+5*b), 2*(a+b)


def test_pole_boundaries():
    # Compare against every internal threshold of the v1 sampler.
    # Bisection over integer tickets uses the independent exact radical reader.
    size = 1 << 64
    for j in range(12):
        for i in range(11):
            a, b = 0, size
            while a+1 < b:
                mid = (a+b)//2
                if law.exact_pole(j, [mid, 0, 0])[0] <= i:
                    a = mid
                else:
                    b = mid
            for ticket, tail in product((a, b), (0, size-1)):
                stream = [ticket, tail, 0]
                assert sample(DIST, j, stream) == law.exact_pole(j, stream)[0]
    with pytest.raises(ValueError, match="Undecided"):
        sample(DIST, 0, [])


def test_settled_parity():
    for level, seed in product((0, 1), (44080000, 44080511)):
        n = 20 * 4**level
        start = opening(DIST, n, seed)
        reference = law.opening(n, seed)
        assert start == reference
        left = law.run(level, start, order=1)
        right = law.run(level, reference, order=2)
        assert left[:2] == right[:2] and left[3] == right[3]
