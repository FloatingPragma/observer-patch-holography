"""Meter checks and counterexamples on complete small spheres."""

import numpy as np
import pytest
from ..unison_loom.circuit_work.release import compare
from .law import settle
from .measure import read
from .report import interval


@pytest.mark.parametrize("repeat", [0, 1])
def test_one_pair(repeat):
    original = settle(0, 456, limit=1, repeat=repeat)
    replay = settle(0, 456, limit=1, repeat=repeat, reverse=True)
    compare(original, replay, hands=True)
    check = read(original, 1, 3, True)
    assert check["endpoint"] == -1 - repeat
    assert check["excess"] == 3 * repeat
    assert len(check["receipts"]) == 4
    if repeat:
        assert check["clicks"] == 0
        with pytest.raises(ValueError, match="unfunded strict repair"):
            settle(0, 456, limit=1, repeat=repeat, extra=-1)
        with pytest.raises(ValueError, match="insufficient supply"):
            read(original, 1, 2, True)
    changed = settle(0, 456, limit=1, repeat=repeat, extra=2)
    assert changed[0] == original[0]
    for k in ("rate", "close", "lo", "hi"):
        np.testing.assert_array_equal(original[1][k], changed[1][k])
    np.testing.assert_array_equal(original[2]["hand"], changed[2]["hand"])
    assert read(changed, 1, 5, True)["endpoint"] == check["endpoint"]
    original[1]["lab"][-1, 2, 0] += 1
    with pytest.raises(ValueError):
        read(original, 1, 3, True)


@pytest.mark.parametrize("level", [0, 1])
def test_ordinary(level):
    x = settle(level, 31910000 + level * 1000)
    y = settle(level, 31910000 + level * 1000, reverse=True)
    compare(x, y, hands=True)
    D = 10 * 4**level
    check = read(x, D, 2 * (D + (D + 2) // 3) - 1, False)
    assert check["changes"] == x[0]["strict_repairs"]
    assert check["field_samples"] == 30 * 4**level * x[0]["passes"]


def test_interval():
    assert interval(64, 0) == [0]
    assert interval(64, 185) == [3]
    assert interval(1, 0) == [0, 1, 2]
    with pytest.raises(ValueError):
        settle(0, 1, limit=1, repeat=2)
