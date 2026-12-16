"""Entropy comparisons independent of either inversion of the six wave links."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, log

import pytest

from . import shared_mark as sh


def entropy(p):
    return -sum(float(x) * log(x) for x in p)


def test_two_readers_and_costs():
    raw = json.loads(sh.OUT.read_bytes())
    assert json.loads(json.dumps(sh.report(), default=str)) == raw
    arms = json.loads(sh.sm.fd.OUT.read_bytes())["trials"]
    assert sh.source() == {0: F(1, 2), 1: F(1, 2)}
    pairs = set()
    for row in raw["sectors"]:
        m = row["m"]
        pairs.update(tuple(pair) for pair in row["records"])
        match = next(arm for arm in arms if arm["level"] == m)
        assert match["GX"][2] == row["GX"]
        assert match["held_b"][3][0] == row["BK_magnetic"]
        assert F(row["signed_contrast"]) == F(m * m, 59049)
        assert F(row["power_change"]) == F(m * m + 3898 * m, 59049)
        assert F(row["detV"]) == F(1, 27)
        assert F(row["p"]) == F(row["hidden_count"], 4)
    assert len(pairs) == 4


def test_all_tangents_and_reference_control():
    rows = json.loads(sh.OUT.read_bytes())["sectors"]
    reference = [F(row["p"]) for row in rows]
    # Use a finite step on the two coordinates, a pure sign reversal,
    # and a variation in which both private marginals stay fair.
    for u, v in [(1, 0), (0, 1), (1, -1), (1, 1)]:
        dp = [u, -u - v, v]
        eps = F(1, 100000)
        ps = [
            [p + t * d for p, d in zip(reference, dp, strict=True)] for t in (-eps, eps)
        ]

        def diff(fun, ps=ps, eps=eps):
            return (fun(ps[1]) - fun(ps[0])) / (2 * eps)

        def unresolved(p):
            return sum(
                float(x) * log(r["hidden_count"]) for x, r in zip(p, rows, strict=True)
            )

        assert diff(entropy) == pytest.approx((u + v) * log(2), abs=5e-9)
        assert diff(unresolved) == pytest.approx(-diff(entropy), abs=5e-9)
        assert diff(lambda p: entropy([p[0] + p[2], p[1]])) == pytest.approx(
            0, abs=1e-9
        )
        for p in ps:
            direct = entropy(
                [
                    x / r["hidden_count"]
                    for x, r in zip(p, rows, strict=True)
                    for _ in r["records"]
                ]
            )
            assert direct == pytest.approx(entropy(p) + unresolved(p), abs=1e-14)
            assert direct < log(4)


def test_duplicate_source_keeps_the_wave_but_breaks_the_quadratic_entropy_fit():
    counts = Counter(a + b - c - d for a, b, c, d in product(sh.source(), repeat=4))
    assert [counts[k] for k in range(-2, 3)] == [1, 4, 6, 4, 1]
    for m in counts:
        e, b, c, check, _ = sh.sm.read(m)
        assert sh.decode(e[2][1], c[3]) == m
        assert b[3] == c[3]
        assert check == [F(1, 9)] * 6
    # Calibrate on |m|=1 and hold |m|=2.
    assert log(counts[0] / counts[2]) != pytest.approx(4 * log(counts[0] / counts[1]))


def test_multiple_sources_without_a_gaussian_law():
    for n in (2, 16, 100, 4096):
        row = sh.energy_window(n)
        for m in range(1, row["max_abs_mark"] + 1):
            log_ratio = log(comb(2 * n, n) / comb(2 * n, n + m))
            assert row["lower"] <= log_ratio * n / (m * m) <= row["upper"]
        for sign in (-1, 1):
            m = sign * row["max_abs_mark"]
            e, b, c, check, _ = sh.sm.read(m)
            assert b[3] == c[3] and sh.decode(e[2][1], c[3]) == m
            assert check == [F(1, 9)] * 6
    assert sh.energy_window(4096)["lower"] > F(999877, 1000000)
    assert sh.energy_window(4096)["upper"] < 1
