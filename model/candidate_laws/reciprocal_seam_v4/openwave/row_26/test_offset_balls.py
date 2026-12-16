"""Exact controls and direct recomputation of the aperture comparison."""

import json
from fractions import Fraction

import numpy as np
import pytest

from . import offset_balls as ob
from .crossing_bit import launch_directions


def test_exact_panel_and_counts():
    source = json.loads(ob.INPUTS.read_text())
    effects = ob.panel(source["outcomes"])
    weights = ob.verify_scores(source)
    records, eps = ob.intervals(source, weights)
    assert len(records) == 40
    arms = launch_directions()
    for row in source["observations"]:
        u = (ob.ID, ob.B)[row["phase"]]
        p = u @ arms[row["arm"]] @ u.conj().T / 4096
        slopes = np.einsum("abc,cb->a", effects, p).real
        for counts, sign in zip(row["counts"], (-1, 1)):
            assert (
                max(abs(np.array(counts) / source["copies"] - (1 / 20 + sign * slopes)))
                < eps
            )
        # Direct expectation in the original reference ensemble.
        k = {key: w @ (2 * slopes) for key, w in weights.items()}
        for tag in ("3L", "3R"):
            assert abs(k[tag] - k["2"]) < 1e-14
        if row["arm"] == "R":
            assert abs(k["2"]) + abs(k["5L"]) + abs(k["5R"]) < 1e-14
            assert k["4"] < -4.94e-5
    assert all(ob.needed(r["Z"], r["F"]) > 3.64 for r in records.values())
    assert all(ob.needed(r["R"], r["F"]) > 1.61 for r in records.values())


def test_signed_displacement():
    # Unknown projected dipole cancels even for negative total.
    for d in (-2, 0, 1):

        def k(x, r):
            return Fraction(-(r * r - x * x) - 5 + 2 * x * d, r)

        assert ob.estimate((2, k(0, 2)), (2, 5, k(-2, 5)), (1, 4, k(1, 4))) == -1
    with pytest.raises(ValueError):
        ob.estimate((1, 1), (1, 1, 2), (1, 2, 2))
    report = ob.receipt()
    saved = json.loads(ob.OUT.read_text())
    assert report["controls"] == saved["controls"]
    assert report["cases"] == 40
    for a, b in zip(report["bounds"], saved["bounds"], strict=True):
        assert a["setting"] == b["setting"]
        for k in ("R", "Z"):
            assert abs(a[k] - b[k]) < 1e-10
