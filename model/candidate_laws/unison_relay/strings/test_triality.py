"""Delivered response, exact finite group checks and a control without a lift."""

import json
from math import cos, pi, prod, sqrt
from pathlib import Path

import pytest

from ..echo.test_echo import compare
from . import triality as t


@pytest.fixture(scope="module")
def result():
    r = t.report()
    compare(r, json.loads(Path(__file__).with_name("triality.json").read_bytes()))
    return r


def test_deliveries(result):
    assert result["source"]["seals"] == 6080
    x = result["response"]
    assert x["measured_rank"] == 8
    assert x["launch_singular_values"][-1] == pytest.approx(1 / sqrt(3))
    assert x["rotated_close_entries"] == 543600
    assert x["rotated_close_error"] < 1e-11
    assert x["ignoring_orientation_error"] > 0.7
    assert result["hand"] == dict(
        active_first=96, active_later_through_25=0, differing_paired_entries=0
    )


def test_triangle_and_moments(result):
    x, y = result["generators"]
    assert (t.order(x), t.order(y), t.order(t.compose(x, y))) == (2, 3, 5)
    assert [(r["order"], r["size"]) for r in result["classes"]] == [
        (1, 1),
        (2, 15),
        (3, 20),
        (5, 12),
        (5, 12),
    ]
    assert result["invariant_dimensions"] == dict(
        End_slow=1,
        End_five=1,
        End_other_three=1,
        End_eight=2,
        trilinear=9,
        five_in_homes=1,
        other_three_in_homes=1,
    )
    assert [r["fixed_homes"] for r in result["classes"]] == [20, 0, 2, 0, 0]


def test_half_spin_traces(result):
    # Check the exact weight-multiset comparison by the separate product formula.
    for row in result["classes"]:
        n = row["order"]
        a, b = row["eight"]
        chi = a + b * (1 + sqrt(5)) / 2
        angles = [pi * j / n for j in row["plane_turn_numerators"]]
        assert min(angles) == 0
        for s in row["allowed_lift_signs"]:
            assert s * 8 * prod(cos(x) for x in angles) == pytest.approx(chi)
        # Swapping the two threes is also compatible with the lift test.
        t.spin(n, tuple(sum(v) for v in zip(row["five"], row["slow"], strict=True)))


def test_eight_dimensions_alone_do_not_suffice():
    # The spatial three with five trivial lines also has determinant +1,
    # but an involution here is just one pi rotation, with lifts of order 4.
    with pytest.raises(ValueError, match="lift order"):
        t.spin(2, (4, 0))
