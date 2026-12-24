"""Exact sector bounds and full-turn receipts."""

from pathlib import Path
import json

import pytest

from . import kernel
from .disks import record
from .dispersion import infer, interpolate, score
from .precision import certificate
from .symbol import classify, coefficients, determinant_checks


def stored(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def test_rule():
    trial = kernel.local()
    assert trial == stored("local")
    assert trial["scores"] == dict(correct=280, bypass=154, reverse=154, erase=163)


def test_comparison():
    determinant_checks()
    flags = classify()
    assert [n for n in flags if flags[n] == "below"] == [7937, 936]
    assert [n for n in flags if flags[n] == "above"] == [-1046, -7033]


@pytest.mark.parametrize("seed", [14130239, 14130240])
def test_separated_receivers(seed):
    d = record(seed)
    assert d == stored(f"disk_{seed}")
    certificate(d)
    result = score(d)
    assert result["right"] == [6, 6, 26, 26] and result["wrong"] == [0, 0, 0]
    assert result["rank"] == 19 and result["speed_squared"] == "4/81"
    a, b = [infer(v[:40]) for v in d["books"][:2]]
    for s in (-3, -2, 0, 6):
        assert interpolate(a, b, s) == coefficients(s)
    with pytest.raises(ValueError, match="Underdetermined"):
        infer(d["books"][2][:40])
    swapped = dict(d, books=[v[:] for v in d["books"]])
    swapped["books"][2][20] += 1
    assert score(swapped)["right"] == [6, 6, 25, 26]
