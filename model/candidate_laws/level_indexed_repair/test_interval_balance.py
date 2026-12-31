"""Calibrate by comparison and challenge both the exact and finite-width claims."""

from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import pytest


HERE = Path(__file__).parent / "experiments" / "interval_balance"
B = run_path(str(HERE / "balance.py"))
S = run_path(str(HERE / "sweep.py"))
SAMPLES = list(product(range(3), repeat=3))
TIES = {(1, 0, 0), (2, 1, 0), (0, 0, 1), (1, 1, 1), (2, 2, 1), (0, 1, 2)}


def sign(x):
    return int(x > 0) - int(x < 0)


@pytest.mark.skipif(sys.platform != "linux", reason="Native C11 replay on Linux")
def test_outside_signal_then_fork_comparisons():
    from . import Settlement, prepare

    assert S["separate_mark"](prepare, Settlement) == [
        (0, [5, 17, 149, 146, 3, 144]), (2, [5, 17, 3, 18, 149, 144]),
        (0, [3, 17, 147, 146, 5, 144]), (2, [3, 17, 5, 18, 147, 144]),
    ]
    for level in range(5):
        scores = S["sweep"](level, prepare, Settlement)
        assert all(scores[p] == 0 for p in TIES)
        assert scores[1, 0, 1] == 1
        assert scores[1, 2, 2] == 0
        assert scores == {(i, j, d): sign(i-j+d-1) for i, j, d in SAMPLES}


def test_any_positive_ratio_fits_the_small_sweep_at_finite_resolution():
    for ratio in (F(1, 100000), F(2, 3), F(1), F(7), F(100000)):
        t = 4 / (1 + ratio)
        assert (4-t) / t == ratio
        for i, j, d in SAMPLES:
            diff = (0, t, 4)[i] - 2*j + 2*(d-1) + 1 - t/2
            assert (0 if abs(diff) <= 1 else sign(diff)) == sign(i-j+d-1)


def test_archive_and_controls():
    raw = gzip.decompress(B["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == "54103027072d63fb59bda7a7ffdf4b4f305df18562e951216c0de1ea2c4a31e8"
    runs = json.loads(raw)
    assert list(B["check"](runs)) == [
        (1, 1, 149, 150, 13, (F(1, 2), F(2))),
        (2, 1, 615, 612, 25, (F(3, 4), F(4, 3))),
        (3, 1, 2439, 2436, 49, (F(7, 8), F(8, 7))),
        (4, 1, 9735, 9732, 97, (F(15, 16), F(16, 15))),
        (5, 1, 36869, 36892, 193, (F(31, 32), F(32, 31))),
        (202, 114405, 115315, 115318, 241, (F(39, 40), F(40, 39))),
    ]
    assert all(row[3] == [129, 129] for row in runs["202"])
    centre = runs["202"][0]
    centre[3][0] = 144
    with pytest.raises(AssertionError):
        list(B["check"](runs))
    centre[3][0] = 129
    centre[1][0][3] = 1
    with pytest.raises(AssertionError):
        B["result"](centre[1][0])


def test_ratio_cutoffs_and_a_single_unconstrained_site():
    for n in (2, 4, 8, 16, 32, 40):
        lo, hi = B["bound"](n)
        for r in (lo, lo+F(1, 100000), F(1), hi-F(1, 100000), hi):
            groups = {-1: [], 0: [], 1: []}
            for w in B["programmes"](n):
                a, c = w.count("A"), w.count("C")
                groups[sign(c-a)].append(r*c-a)
            possible = (max(groups[-1]) < min(groups[0])
                        and max(groups[0]) < min(groups[1]))
            assert possible == (lo < r < hi)
        # One site's first increment can be tiny with a fixed asymmetric
        # acceptance interval. The bound concerns sums over the train.
        epsilon = F(1, 100000)
        for w in B["programmes"](n):
            delta = w.count("C") - w.count("A")
            position = delta + (1-epsilon) * (w[0] == "A")
            assert (0 if 0 <= position <= 1-epsilon else sign(position)) == delta


@pytest.mark.skipif(sys.platform != "linux", reason="Native C11 replay on Linux")
def test_native_matches_short_trains():
    from . import Settlement, prepare

    archived = json.loads(gzip.decompress(B["FILE"].read_bytes()))
    for level in (1, 2, 3):
        assert S["ACQUIRE"]["acquire"](level, prepare, Settlement) == archived[str(level)]


def test_passages_and_presets():
    from collections import Counter
    from math import comb

    p = run_path(str(HERE / "passages.py"))
    raw = gzip.decompress(p["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == "2eab6982c5541c27f7308f7c32ffd0fdbefcdf92373ff735c3082cb17fd94d1a"
    data = json.loads(raw)
    assert list(p["check"](data)) == [("0123", 81), ("1234", 81)]
    # Enumerate the inverse independently, including the impossible answers.
    possible = {}
    for pair in product((1, 2, 3), range(32)):
        try:
            possible[pair] = p["decode"](*pair)
        except AssertionError:
            pass
    assert len(possible) == len(set(possible.values())) == 48
    for series in data.values():
        sizes = Counter()
        for word, (first, second) in series:
            answers = tuple(r[0][3] for r in first)
            assert tuple(r[0][3] for r in second) == answers
            a, bits = possible[answers[0], answers[3]]
            assert a == word.count("A")
            assert [i for i in range(4) if bits & 1 << i] == [
                i for i, state in enumerate(word) if state == "P"
            ]
            sizes[a, bits] += 1
        assert sizes == {(a, bits): comb(4 - bits.bit_count(), a)
                         for a, bits in possible.values()}
    # A payment with zero labels still carries a definite answer.
    assert possible[1, 0] == (0, 15)
    assert possible[1, 15] == (4, 0)
    # Corrupt only the join's tagged incoming label, then only the local witness.
    runs = data["0123"][0][1][0]
    saved = runs[3][0][2]
    runs[3][0][2] = "03" + saved[2:]
    with pytest.raises(AssertionError):
        list(p["check"](data))
    runs[3][0][2] = saved
    runs[2][1] = "AAAA"
    with pytest.raises(AssertionError):
        list(p["check"](data))
