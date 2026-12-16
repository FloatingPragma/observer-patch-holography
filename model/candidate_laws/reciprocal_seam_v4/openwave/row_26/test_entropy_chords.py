"""Independent endpoint, raw-edge and source-inversion checks."""

from fractions import Fraction as Q
import json
from math import log, pi

import pytest

from . import entropy_chords as ec


def test_exterior_controls_and_receipt():
    raw = json.loads(ec.OUT.read_text())
    for case, x, y, b in (
        ("equal_switch_work", 4, Q(135, 32), Q(1, 2)),
        ("fixed_crossing_price", 6, Q(11, 2), 0),
    ):
        table = raw["input_contrasts"][case]
        assert (Q(table["x"]), Q(table["y"])) == (x * ec.C, y * ec.C)
        assert ec.source(Q(table["x"]), Q(table["y"])) == (ec.C, b * ec.C)
    for key, result in ec.receipt().items():
        if key in ("input_contrasts", "same_price_controls") or isinstance(result, str):
            assert raw[key] == result
        else:
            assert raw[key] == pytest.approx(result, abs=1e-17, rel=1e-13)


def test_equal_energy_and_null_controls():
    d = ec.matched_energy()
    assert [Q(row["active"]) for row in d.values()] == [1, 1, 2, Q(85, 21)]
    assert [Q(row["central"]) for row in d.values()] == [1, 0, 1, 1]
    assert d["crossing_only"]["x_over_C"] == "-2"
    assert d["crossing_only"]["y_over_C"] == "-41/32"
    for row in d.values():
        c, b = ec.source(Q(row["x_over_C"]), Q(row["y_over_C"]))
        assert c == Q(row["central"]) and 2 * b == Q(row["crossing_weight"])
        assert c + 2 * b == Q(row["active"])
    blind = d["four_count_null"]
    assert 4 * Q(blind["central"]) == Q(21, 16) * Q(blind["crossing_weight"])


def test_entropy_sign_and_held_refinement():
    def entropy(p, refine):
        law = (0.2, 0.6 - p, p, 0.2) if refine else (1 - p, p)
        return -sum(i * log(i) for i in law)

    for p, refine, ratio in ((0.3, False, 7 / 3), (0.3, True, 1), (0.25, True, 1.4)):
        row = ec.gain(str(p), refine)
        delta = entropy(p + 1 / 4096, refine) - entropy(p - 1 / 4096, refine)
        assert row["finite_gain"] == pytest.approx(delta, abs=7e-16, rel=0)
        assert row["linear_gain"] == pytest.approx(log(ratio) / 2048, abs=1e-18)
        assert 2 * row["eta_L_linear"] == -row["eta_J_linear"]
    assert ec.gain("0.3", True)["finite_gain"] == 0
    assert ec.gain("0.3")["finite_gain"] > ec.gain("0.3")["linear_gain"] > 0


def test_sharp_finite_budget_from_six_signed_edges():
    # Curvature-only squared chord terms for XY, XZ, YZ on each arm.
    # Perturb *every* edge against the inferred sign. Shared radial
    # edges receive the same error on repeated occurrences.
    weighted = (1 / 3, 1 / 3, 1)
    low, high = (1, 2, -1), (-2, 0, 3)
    r, eta, err = 0.3, 1.7, 1e-6
    combined, scalar = 0.0, 0.0
    for w, lo, hi in zip(weighted, low, high, strict=True):
        a, b = -(r**4) * lo / 3, -(r**4) * hi / 3
        ell = -err - err - err - (a + err) + (a - err) + (a - err)
        jay = 4 * (-err - err - 2 * err) - (b + err) - 4 * (b / 4 + err)
        combined += w * (jay + 2 * ell)
        scalar += 2 * w * (hi - lo)
    allowance, reserve = 3e-7, 2e-6
    gain = eta * (2 * pi * r**4 * scalar / 15 + allowance) + reserve
    expected = ec.floor(gain, reserve, eta * allowance, eta * err)
    assert eta * combined == pytest.approx(expected, abs=2e-16, rel=0)
    assert expected > 0
    assert ec.floor(gain, slack=gain) == 0
