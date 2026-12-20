"""Read the pinned 929 preparations and test the detector and controls."""

import json

import numpy as np
import pytest

from ....unison_reply import packet
from . import seats, transverse


@pytest.fixture(scope="module")
def result():
    return transverse.report()


def test_first_panel(result):
    assert result["receipt"] == packet.digest(seats.BOOK)
    assert result["home"] == 8 and result["corners"] == [0, 12, 14]
    assert result["first_equal_pairs"] == 8
    assert result["flip_order"] == [63, 7, 61]
    # Both chosen probes register locally. The middle one only registers outside.
    assert result["first_changed_vertices"] == [[12, 18], [1, 18], [12, 14]]
    first = result["response"][0]
    assert first["ratio"] == 1
    assert first["single"]["area"] == pytest.approx(0.12927303048335, abs=1e-11)
    assert first["single"]["gram"] == first["vacancy"]["gram"]


def test_second_panel_and_cascade(result):
    assert result["second_vertices"] == 336
    second = result["response"][1]
    assert second["ratio"] == pytest.approx(14.56443671082, abs=1e-9)
    np.testing.assert_allclose(
        result["second_vacancy_given_single"]["gram"],
        second["vacancy"]["gram"],
        atol=1e-11,
        rtol=0,
    )
    rows = {tuple(r["flips"]): r for r in result["second_pairs"]}
    assert rows[0, 0, 0]["gain_changes"] == {}
    assert rows[0, 1, 0]["gain_changes"] == {"7": 1, "8": 1, "79": 1}
    assert rows[1, 0, 1]["oriented_sum_at_8"] == [-3, 3, -1]
    errors = result["second_errors"]
    assert max(errors["full"]["max_by_block"]) < 1e-11
    assert {k: v["misses"] for k, v in errors.items()} == {
        "full": 0,
        "unchanged": 24,
        "reversed": 24,
        "direct_only": 14,
    }
    for k in ("unchanged", "reversed", "direct_only"):
        assert errors[k]["max_at_8"] > 0.3


def test_saved_report(result):
    saved = json.loads(transverse.OUT.read_text())
    assert saved["receipt"] == result["receipt"]
    assert saved["first_changed_vertices"] == result["first_changed_vertices"]
    for got, want in zip(result["response"], saved["response"], strict=True):
        for cls in ("single", "vacancy"):
            np.testing.assert_allclose(
                got[cls]["gram"], want[cls]["gram"], atol=1e-11, rtol=0
            )
    for name, row in result["second_errors"].items():
        expected = saved["second_errors"][name]
        assert row["misses"] == expected["misses"]
        np.testing.assert_allclose(
            row["max_by_block"], expected["max_by_block"], atol=1e-11, rtol=0
        )
