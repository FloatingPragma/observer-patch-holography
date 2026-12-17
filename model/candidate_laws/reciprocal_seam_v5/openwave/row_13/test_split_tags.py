"""The same nine stock reports separate a profile, tags and a split control."""

import json
from fractions import Fraction
from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path

import numpy as np

from . import split_tags as s

W = s.guard.WORDS


def swap(j):
    words = list(map(tuple, W))
    return [words.index(w[:j] + w[j : j + 2][::-1] + w[j + 2 :]) for w in words]


def test_exact_score_on_all_splits_and_whole_signed_space():
    # Inside one determinant, arbitrary internal colour correlations are retained.
    triples = [[0, i, j] for i, j in combinations(range(1, 6), 2)]
    d = np.stack(
        [s.guard.sign(t) * s.guard.sign(s.guard.complement(t)) for t in triples], 1
    )
    assert np.all((d**2).sum(0) == 36)
    assert np.all(s.SCORE @ (d**2) == 0)
    # Twice each even projector on fixed positive ranks. They commute.
    eye = np.eye(len(W), dtype=np.int64)
    a, b, c = [eye + eye[swap(j)] for j in (0, 2, 4)]
    signed = 4 * eye + 2 * a @ b @ c - 3 * (a + b + c)
    assert np.array_equal(d.T @ signed @ d, 4 * d.T @ (s.SCORE[:, None] * d))
    # One odd and two even outcomes would give eigenvalue -2. All are absent.
    for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
        assert not ((2 * eye - x) @ y @ z @ d).any()
    # A product across the alternating ranks gives more tags than the data.
    interleaved = d[:, triples.index([0, 2, 4])]
    assert (s.K == 3) @ (interleaved**2) == 6


def test_four_local_settings():
    # Sum the four same-answer effects for a pair: identity plus swap.
    # Fourier phases with linear and quadratic coefficients summed mod 3.
    for i, j, k, m in product(range(3), repeat=4):
        same = int(i == j == k == m)
        powers = [
            (a * (i * i + j * j - k * k - m * m) + b * (i + j - k - m)) % 3
            for a, b in product(range(3), repeat=2)
        ]
        assert powers.count(1) == powers.count(2)
        assert 9 * same + powers.count(0) - powers.count(1) == 9 * (
            (i, j) == (k, m)
        ) + 9 * ((i, j) == (m, k))
    # With failure sum <=.0001 the product bound stays below .0005.
    assert 2 * 0.0001 / (1 - 1 / sqrt(3)) < 0.0005


def test_first_two_exchanges_exact():
    # For a sharp layout the second placement is the only one requiring interference.
    d = s.guard.sign([0, 1, 2]) * s.guard.sign([3, 4, 5])
    y = d + 1j * d[swap(2)]
    z = y + 1j * y[swap(1)]

    def score(x):
        return int(np.vdot(x, s.SCORE * x).real)

    assert score(d) == score(y) == 0
    assert score(z) == 72 and np.vdot(z, z) == 144
    assert not np.any(z[s.K == 3])
    assert Fraction(comb(5, 2), comb(9, 6)) * Fraction(72, 144) == Fraction(5, 84)
    for word in (d, d[swap(2)]):
        assert score(word + 1j * word[swap(1)]) == 0


def test_joint_replay():
    receipt = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    run = s.report()
    for arm in ("N", "P"):
        a, b = run.pop(arm), receipt.pop(arm)
        assert a.keys() == b.keys()
        for key in ("delayed", "minima_27_128"):
            np.testing.assert_allclose(a[key], b[key], atol=3, rtol=0)
        for key in ("direct", "sign_at_a"):
            assert a[key].keys() == b[key].keys()
            for date in a[key]:
                np.testing.assert_allclose(a[key][date], b[key][date], atol=3, rtol=0)
        eps = 0.00013
        assert s.u.cost_error() + 1e-7 < eps
        h, t, k, z, c = (np.asarray(b["delayed"]) / s.u.UNIT).T
        np.testing.assert_allclose(12 * t - 3 * k + h, z, rtol=0, atol=1e-7)
        assert min(t[0]) - eps > (0.014 if arm == "N" else 0.017)
        assert min(z[0]) - eps > (0.00366 if arm == "N" else 0.00129)
        assert min(c[0]) - eps > (0.0143 if arm == "N" else 0.00646)
        assert (t[2] > t[0]).all() and (abs(z[2]) < 1e-8).all()
        early = b["sign_at_a"]
        assert early["free"] == b["direct"]["2"]
        assert (
            abs(early["free"][4] / s.u.UNIT - 5 / 84) < 1e-8 and early["marked"][4] == 0
        )
        assert b["direct"]["0"][4] == b["direct"]["1"][4] == 0
        _, t, _, z, c = np.array(b["minima_27_128"]) / s.u.UNIT
        assert t > 0.00811 and z > 0.00264 and c > 0.01149
    assert json.loads(json.dumps(run)) == receipt
