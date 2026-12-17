"""Check the archived finite accounting and the bounds of its declared conversion."""

import json
from decimal import Decimal as D
from fractions import Fraction as F

import pytest

from . import rail_deposit as dep
from .rail_motion import read


def test_enclosure_and_unchanged_rim():
    r = read("rail_deposit")
    assert r == json.loads(json.dumps(dep.make()))
    assert len(r["trials"]) == 9
    for row in r["trials"]:
        assert F(row["work"]) == F(row["t"], 27)
        assert F(row["one_ring_only"]) + F(row["core_only"]) == F(row["work"])
        assert all(F(v) == 0 for v in row["rim_change_on_return"])


def test_branch_and_calibration_controls():
    assert dep.cosmological_loss(D(0), D(1)) == (0, 0)
    with pytest.raises(ValueError):
        dep.cosmological_loss(D(-1), D(1))
    with pytest.raises(ValueError):
        dep.cosmological_loss(dep.C**2 / dep.G, D(1))
    with pytest.raises(ValueError):
        dep.calibrated(F(1, 27), ticks=0)
    q = dep.calibrated(F(1, 27))
    assert q["field_equivalent_kg"] == q["inverse_control_kg"]
