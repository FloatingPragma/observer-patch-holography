"""Separate the local price and field. Check all paths and two exact aliases."""

import json
from math import pi

import numpy as np
import pytest
from flint import arb, ctx

from . import hidden_price as h


def test_coverage_and_held_reverse_charge():
    raw = h.report()
    saved = json.loads(h.OUT.read_bytes())
    assert raw["manifest"] == saved["manifest"]
    assert raw["C_deficits"] == saved["C_deficits"] == [0, 3, 4]
    assert len(raw["panels"]) == 8
    routes = [p["contacts"] for p in raw["panels"]]
    assert {i for path in routes for i in path} == set(range(16))
    assert len({p[-1] for p in routes}) == 8
    count = extra = 0
    for now, old in zip(raw["panels"], saved["panels"], strict=True):
        assert now["contacts"] == old["contacts"] and now["homes"] == old["homes"]
        assert sum(c["profiles"] for c in now["cases"]) == 432
        for r, s in zip(now["cases"], old["cases"], strict=True):
            assert list(r["outward"]) == s["outward"] and r["profiles"] == s["profiles"]
            count += bool(r["profiles"])
            extra += not r["profiles"]
            np.testing.assert_allclose(r["C_inputs"], s["C_inputs"], rtol=0, atol=1e-12)
            for key in ["C_prediction", "active_only", "C_held"]:
                assert abs(r[key] - s[key]) < 1e-9
            assert abs(r["C_held"] - r["C_prediction"]) < 1e-9
            assert abs(r["C_held"] - r["active_only"]) > 0.00124
    assert (count, extra) == (34, 3)


def test_independent_rate_uncertainty():
    with ctx.workprec(128):
        for panel in json.loads(h.OUT.read_bytes())["panels"]:
            tags = panel["contacts"]
            layers = 3 if min(tags) < tags[1] < max(tags) else 2
            for row in panel["cases"]:
                # The input is local probabilities only, with no list of fields.
                fit = h.invert(row["C_inputs"], 1e-9)
                assert [e for _, _, e in fit] == row["outward"]
                loss = arb(0)
                for g, chi, e in fit:
                    dg, dc = abs(g - arb.pi() / 4), abs(chi - arb(1) / 108)
                    assert dg < 1.8e-7 and dc < 1.03e-5
                    assert abs(chi / g - 1 / (27 * arb.pi())) < 1.32e-5
                    loss += 4 * (dg + layers * 2 * abs(2 * e - 4) * dc)
                gap = abs(row["C_held"] - row["active_only"])
                assert loss < 0.00181 and gap > 5 * loss + 1e-8


def test_crossed_price_and_field_controls():
    g, chi = pi / 4, 1 / 108
    jump = h.kernel.strict_price.jump
    # Doubling the price at field 6 and changing the field to 14
    # give the very same signed price jump for deficit 4.
    assert 2 * (2 * 6 + 4) == 2 * 14 + 4
    true = jump(g, chi, 3 * (2 * 14 + 3))
    doubled = jump(g, 2 * chi, 3 * (2 * 6 + 3))
    assert doubled - true > 0.00194
    route = next(
        r
        for r in json.loads(h.OUT.read_bytes())["panels"]
        if r["contacts"] == [10, 12, 15]
    )
    last = route["cases"][-1]
    with ctx.workprec(128):
        assert abs(h.kernel.peel(last["C_inputs"][1], 1e-9)[2] - true) < 2e-6
    # If each stock arm is allowed its own field, even signed prices
    # for all four probes need not determine the coefficient.
    for j in h.PROBES:
        fixed = [(g, chi, e) for e in (0, -3, 4)]
        drifting = [(g, chi / 3, 3 * e + j) for _, _, e in fixed]
        assert all(2 * (3 * e + j) + j == 3 * (2 * e + j) for _, _, e in fixed)
        assert h.forecast(route["contacts"], fixed, j) == pytest.approx(
            h.forecast(route["contacts"], drifting, j), rel=0, abs=1e-13
        )


def test_blind_reader_detects_a_price_change_at_fixed_distance():
    """Sensitivity control only. A different action doubles the last price."""
    # Three consecutive layers, as on path [10,12,15].
    from scipy.linalg import expm

    g, chi = pi / 4, 1 / 108
    inputs = []
    for j in [0, 3, 4]:
        unit = np.eye(4)
        potential = chi * j * (12 + j) * np.array([0, 1, 2, 4])
        for i in range(3):
            delta = np.eye(4)[i] - np.eye(4)[i + 1]
            generator = g * np.outer(delta, delta) + np.diag(potential)
            unit = expm(-1j * generator) @ unit
        inputs.append([h.kernel.rate(unit, *q) for q in h.kernel.QUESTIONS[:6]])
    with ctx.workprec(128):
        first, second, last = h.invert(inputs, 1e-9)
        assert [x[-1] for x in [first, second, last]] == [6, 6, 6]
        assert abs(last[1] / last[0] - 2 / (27 * arb.pi())) < 1e-5
        assert last[1] / last[0] > 1.99 * (second[1] / second[0])
