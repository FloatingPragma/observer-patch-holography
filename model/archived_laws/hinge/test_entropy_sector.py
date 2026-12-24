"""Measured multiplicity, modular pairing and preparation controls for Hinge."""

import json
from fractions import Fraction as F
from itertools import combinations, product
from math import log
from pathlib import Path

import numpy as np
import pytest

from . import law
from .entropy_sector import LINKS, SEEDS, comparison, observe, panel, recover_counts

TAU = (F(1, 6), F(2, 3), F(1, 6))


@pytest.fixture(scope="module", params=SEEDS)
def measured(request):
    trials = list(panel(request.param))
    rows = [observe(*trial) for trial in trials]
    record = Path(__file__).parent / "records/entropy_sector.json"
    assert rows == json.loads(record.read_text())[str(request.param)]
    return rows, trials


def test_independent_readers_and_local_balance(measured):
    rows, trials = measured
    for row, (s, _, signs, words), pair in zip(rows, trials, combinations(LINKS, 2)):
        assert row["exterior"] == [int(link in pair) for link in LINKS]
        a, b, c, d = row["exterior"]
        assert row["home0_repairs"] == [a, b]
        assert list(map(abs, row["home0_first_words"])) == [3 * (3 + a), 3 * (3 + c)]
        assert row["X"] == a + b and row["Y"] == a + c
        assert row["B"] == (a != b) + (c != d)
        assert row["E"] == 210 - row["B"] == 208 + 2 * (row["X"] - 1)**2
        means = np.array([law.means(w) for w in words]).astype(int)
        assert np.array_equal(means[7:], row["late_means"])
        assert means[0].sum() == 64
        assert np.array_equal(recover_counts(s, signs, means[7], means[8]), means[0])
        delivered = words[1:, s.across, s.back]
        assert np.array_equal((delivered**2).sum(axis=2), 9 * (words[:-1]**2).sum(axis=2))
        assert (words[8]**2).sum() == 3 * 9**8 * row["E"]
        with pytest.raises(ValueError, match="late readings"):
            recover_counts(s, signs, means[7], means[8] + 1)


def test_record_multiplicities(measured):
    rows, _ = measured
    for row in rows:
        x = row["X"]
        by_count = {tuple(r["exterior"]) for r in rows if r["X"] == x}
        by_side = {tuple(r["exterior"][2:]) for r in rows
                   if r["home0_repairs"] == row["home0_repairs"]}
        c, d = row["exterior"][2:]
        assert len(by_count) == 2**row["B"] == 6 * TAU[x]
        assert len(by_side) == 2**(c != d) == 2**(row["B"] // 2)
        assert 1 / TAU[x] == F(6, 2**(210 - row["E"]))
    # Retaining one more arrival resolves all six preparations.
    assert len({(*r["home0_repairs"], abs(r["home0_first_words"][1])) for r in rows}) == 6


def test_retained_bit_and_central_term(measured):
    rows, _ = measured
    for masses in ((1, 1), (1, 2)):
        weights = [masses[r["home0_repairs"][0]] for r in rows]
        ref, matrix, target = comparison(rows, weights, retain=True)
        assert ref == target
        for i, j in product(range(4), repeat=2):
            assert ref[i] * matrix[i][j] == ref[j] * matrix[j][i]
            assert i // 2 == j // 2 or matrix[i][j] == 0
        for i in range(4):
            a, b = divmod(i, 2)
            mass = F(masses[a], sum(masses))
            # Exponentiate the central split for an exact rational check.
            assert 1 / ref[i] == F(3, 2) / mass * 2**((a + b - 1)**2)


def mean(rows, weights, field):
    return sum(F(w, sum(weights)) * row[field] for row, w in zip(rows, weights))


def deficit(p):
    return sum(v * log(v / t) for v, t in zip(p, TAU))


def test_variation_and_wrong_pairing(measured):
    rows, trials = measured
    history = np.stack([trial[-1] for trial in trials])
    ref = [8] * 6
    tau, matrix, target = comparison(rows, ref)
    assert tau == target == TAU
    assert matrix == ((0, 1, 0), (F(1, 4), F(1, 2), F(1, 4)), (0, 1, 0))
    for i, j in product(range(3), repeat=2):
        assert tau[i] * matrix[i][j] == tau[j] * matrix[j][i]
    for direction in (-1, 1):
        weights = [8 + direction * (-1 if r["X"] == 1 else 2) for r in rows]
        assert np.array_equal(np.tensordot(weights, history, axes=1), 8 * history.sum(axis=0))
        t = F(direction, 12)
        for field, slope in (("E", 2), ("B", -2), ("crossed", 1)):
            assert mean(rows, weights, field) - mean(rows, ref, field) == slope * t
        p, kernel, q = comparison(rows, weights)
        assert p == (tau[0] + t/2, tau[1] - t, tau[2] + t/2)
        assert kernel == matrix and deficit(p) > deficit(q)


def test_changing_the_conditional_preparation_breaks_stationarity(measured):
    rows, trials = measured
    weights = (8, 4, 12, 12, 4, 8)
    history = np.stack([trial[-1] for trial in trials])
    assert np.array_equal(np.tensordot(weights, history, axes=1), 8 * history.sum(axis=0))
    p, _, q = comparison(rows, weights)
    assert p == TAU and q == (F(1, 12), F(5, 6), F(1, 12))
    assert deficit(p) - deficit(q) == pytest.approx(-0.07042842933518394)
