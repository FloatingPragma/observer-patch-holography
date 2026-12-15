"""Check saturation, sharp obstructions and response with the same seven reports."""

from fractions import Fraction
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np
import pytest

from . import cap_budget as c


def test_code_and_reference():
    assert json.loads(c.OUT.read_text()) == c.receipt()
    ref = np.eye(7) + np.ones((7, 7))
    assert np.array_equal(c.q.word_rates(ref) * 16, c.REFERENCE)
    idx, d = c.code()
    assert d.tolist() == [5, 3, 3, 3, 3, 3, 3, 5]
    assert np.array_equal(np.repeat(np.arange(8), d)[idx], c.region("BCD"))
    assert np.all(c.group_rates(c.REFERENCE, idx) == 8)
    # Even an adaptive stop after only three outside signs merges the
    # two all-plus-prefix continuations, regardless of which side was omitted.
    for rest in "AEFG":
        mask = np.all(
            c.q.SIGNS[:, [j for j, k in enumerate(c.q.g.ALL) if k != rest]] == 1, axis=1
        )
        assert c.REFERENCE[mask].sum() == 11


def test_slopes_and_finite_corrections_from_matched_records():
    arms = json.loads(c.q.OUT.read_text())["words_unmixed"]
    idx, d = c.code()
    for t in (5, 6):
        slope = c.receipt()["slopes"][str(t)]
        for a, letter in enumerate("XY"):
            # Endpoint preparations within the uniform branch differ by X/56 or Y/56.
            dy = np.array(arms[letter + "+1"][t - 5]) - arms[letter + "-1"][t - 5]
            assert np.array_equal(dy, 256 * c.derivative(t)[a])
            signs = slope["sector"][a]
            assert signs[0] + signs[-1] == (-128 if a == 0 or t == 6 else 0)
            target = log(5 / 3) / 7 if a == 0 or t == 6 else 0
            assert slope["entropy"][a] == round(c.SCALE * target)
            assert (
                slope["constant_dimension"][a]
                == slope["entropy"][a]
                == -slope["edge"][a]
            )
            for field, key, base, limit in (
                ("sector", c.region("BCD"), d, Fraction(12, 35)),
                ("refined", idx, [1] * 28, Fraction(3, 4)),
            ):
                v = slope[field][a]
                assert np.array_equal(c.group_rates(dy, key), 2 * np.array(v))
                assert not sum(v)
                assert (
                    sum(
                        Fraction(28 * n * n, 896**2 * int(p))
                        for n, p in zip(v, base, strict=True)
                    )
                    <= limit
                )
        np.testing.assert_allclose(
            -c.derivative(t) @ np.log(c.REFERENCE / 224) / 7,
            [0.42487128, 0.21243564],
            rtol=0,
            atol=5e-9,
        )
        other = c.q.local(c.q.word_rates((3 * np.eye(7) + np.ones((7, 7))) / 28), "BCD")
        residual = c.q.local(c.derivative(t)[0] / 7, "BCD") @ np.log(d / other)
        assert abs(residual - log(51 / 65) / 7) < 1e-14


def test_inherited_guard_refinements_cannot_generate_the_sky():
    src = (
        Path(__file__).resolve().parents[3]
        / "reciprocal_seam/openwave/row_26/rim_capacity/receipt.json"
    )
    rows = json.loads(src.read_bytes())["conditional_words"]
    assert len(rows) == 12
    assert all(r["ordinary_weight"] == r["distinct_full_completions"] for r in rows)
    n = sum(r["ordinary_weight"] for r in rows)
    assert n == 132 and n % 7

    # Exact minimum over integer histograms. cost[k] is the minimum
    # numerator of the L1 distance after allocating k guard refinements.
    def optimal_tv(weights):
        cost = [0]
        for w in weights:
            loss = [abs(28 * i - n * int(w)) for i in range(n + 1)]
            cost = [
                min(p + loss[k - j] for j, p in enumerate(cost[: k + 1]))
                for k in range(n + 1)
            ]
        return Fraction(cost[n], 2 * n * 28)

    _, d = c.code()
    assert optimal_tv([1] * sum(d)) == Fraction(10, 231)
    assert optimal_tv(d) == Fraction(1, 154)


def test_overlapping_larger_regions_and_steady_variation():
    for h, low in (("ABCF", [5, 10]), ("CDEG", [3, 12])):
        with pytest.raises(ValueError, match="insufficient outside records"):
            c.code(h)
        idx, d = c.code(h, 4)
        assert sorted(d) == [5] * 6 + [7] * 8 + [13] * 2
        assert np.array_equal(
            np.repeat(np.arange(16), d)[idx], np.repeat(c.region(h), 4)
        )
        assert np.all(c.group_rates(np.repeat(c.REFERENCE, 4), idx) == 8)
        assert 3 * 2 < max(c.REFERENCE) <= 4 * 2
        tables = [c.group_rates(128 * c.derivative(t), c.region(h)) for t in (5, 6)]
        for table in tables:
            assert np.array_equal(table, np.rint(table))
            assert np.array_equal(table[:, [0, 15]].sum(axis=1), [-32, -64])
        expected = np.zeros(16)
        expected[[0, 15]] = -32
        expected[low] = 32
        assert np.all(d[low] == 5)
        assert np.array_equal((tables[0][1] + tables[1][1]) / 2, expected)
    ratios = [
        Fraction(25 * a * b, 169 * d * e)
        for a, b, d, e in product(range(1, 9), repeat=4)
    ]
    assert min(max(r, 1 / r) for r in ratios) == Fraction(507, 500)


def test_single_common_code_requires_extra_randomness():
    assert set("".join(c.q.groups())) == set(c.q.g.ALL)
    # The same independent ten-valued input is used for every word.
    # Widths in units 1/28 refine equal parts for counts 1,2,4 and 7.
    cuts = np.array(sorted(set(range(0, 29, 4)) | set(range(0, 29, 7))))
    assert len(cuts) == 11
    n = c.REFERENCE
    assert set(n) == {1, 2, 4, 7}
    key = (np.cumsum(n) - n)[:, None] + n[:, None] * cuts[:-1] // 28
    assert key.max() == 223
    assert np.all(
        c.group_rates((n[:, None] * np.diff(cuts)).ravel(), key.ravel()) == 28
    )
    assert np.array_equal(
        np.repeat(np.arange(128), n)[key], np.tile(np.arange(128)[:, None], (1, 10))
    )
    for h in c.q.groups():
        assert np.array_equal(
            c.group_rates(n, c.region(h)),
            np.bincount(c.region(h)[np.repeat(np.arange(128), n)]),
        )
