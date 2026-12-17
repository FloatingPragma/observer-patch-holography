"""Check observer records and propagation of bounded input errors."""

import json
from itertools import pairwise, permutations
from math import hypot, pi

import pytest
from flint import arb, ctx

from . import strict_price as sp


def test_signed_calibration_and_receipt():
    result = sp.report()
    old = json.loads(sp.OUT.read_text())
    assert result["source"]["manifest"] == old["source"]["manifest"]
    assert list(result["source"]["route"]) == old["source"]["route"]
    assert result["source"]["depths"] == old["source"]["depths"]
    for name in ("calibration", "controls", "second_contact"):
        assert result[name] == pytest.approx(old[name], abs=2e-12)
    cal = result["calibration"]
    p, a = cal["sharp"], cal["strict"]
    g, chi = sp.decode(p, a)
    assert (g, chi) == pytest.approx((pi / 4, 1 / 108), abs=1e-13)
    ctrl = result["controls"]
    assert ctrl["reversed"] == pytest.approx(1 - a, abs=1e-13)
    assert (ctrl["dephased"], ctrl["resonant"]) == pytest.approx((0.5, 0.5), abs=1e-13)
    scale = pi / hypot(g, 4.5 * chi) - 1
    assert sp.jump(g * scale, chi * scale, 9) == pytest.approx(p, abs=1e-13)
    pair = result["second_contact"]
    assert abs(pair["both"] - ctrl["alias_pair"]) > 0.0044
    assert pair["joint"] == pytest.approx(pair["both"], abs=1e-13)
    assert pair["only_charged_positive"] == pytest.approx(
        pair["positive_measured"], abs=1e-13
    )
    assert pair["separate"] - pair["both"] > 0.000275


def test_contrast_on_the_same_twenty_terminal_words():
    rows = sp.report()["held"]
    saved = json.loads(sp.OUT.read_text())["held"]
    assert len(rows) == len(saved) == 4
    for n, row in rows.items():
        assert len(row["joint"]) == 20
        assert row["max_error"]["joint"] < 2e-12
        for key in ("C_lower", "max_error", "joint"):
            assert row[key] == pytest.approx(saved[n][key], abs=2e-12)
    assert rows["1"]["max_error"]["active"] < 2e-12
    assert rows["2"]["max_error"]["active"] > 0.038
    held = rows["8"]["C_lower"]
    assert held["active"] - held["measured"] > 0.27
    assert held["separate"] - held["measured"] > 0.057
    for model in ("joint", "separate", "active"):
        assert max(sum(sp.price(w, model)) for w in permutations((4, 5, 1, 4, 4))) <= 35


def test_price_intervals():
    """All four rates may independently move by 1e-7 about their reported values."""
    result = json.loads(sp.OUT.read_text())
    with ctx.workprec(128):
        p, a = [arb(result["calibration"][k], 1e-7) for k in ("sharp", "strict")]
        ratio = (a - arb(1) / 2) / p
        scale = (1 + ratio**2).sqrt()
        g = (p.sqrt() * scale).asin() / scale
        chi = 2 * g * ratio / 9
        assert abs(g - arb.pi() / 4) < 1.3e-7
        assert abs(chi - 1 / arb(108)) < 4e-8

        def jump(cost):
            w = (g**2 + (cost / 2) ** 2).sqrt()
            assert 0 < w < arb.pi() / 2
            return (g * w.sin() / w) ** 2

        for key, mass, k, radius in (
            ("positive_measured", a, 1, arb(1) / 1000),
            ("both", 1 - a, 16, arb(1) / 10000),
        ):
            paid = arb(result["second_contact"][key], 1e-7) / mass
            cost = arb(k) / 108
            assert jump(cost - radius) > paid > jump(cost + radius)
        assert (arb(1) / 1000 + arb(1) / 10000 + 9 * arb(4) / 10**8) / 6 < 0.000184


def test_coarser_late_control():
    result = json.loads(sp.OUT.read_text())
    with ctx.workprec(128):
        p, a = [arb(result["calibration"][k], 1e-4) for k in ("sharp", "strict")]
        ratio = (a - arb(1) / 2) / p
        scale = (1 + ratio**2).sqrt()
        g = (p.sqrt() * scale).asin() / scale
        chi = 2 * g * ratio / 9
        error = 32 * (abs(g - arb.pi() / 4) + 35 * abs(chi - 1 / arb(108)) / 2)
        assert error < 0.026
        rates = result["held"]["8"]["C_lower"]
        for control in ("active", "separate"):
            assert abs(rates["joint"] - rates[control]) > 2 * (error + 1e-4)


def test_route_relabelled_in_ascending_owner_order():
    order = sorted(sp.ROUTE)
    positions = [order.index(h) for h in sp.ROUTE]
    edges = tuple(pairwise(positions))
    labels = [0, 6, 1, 4, 4]
    ordered = [labels[sp.ROUTE.index(h)] for h in order]
    primary = sp.law.primary(ordered, edges, [0] * 4)
    measured = sp.law.distribution(sp.law.release(primary, edges, 32))
    replay = {tuple(w[i] for i in positions): p for (w, _), p in measured.items()}
    assert len(replay) == len(measured) == 20
    assert replay == pytest.approx(sp.observe(labels, 8), abs=2e-12)
