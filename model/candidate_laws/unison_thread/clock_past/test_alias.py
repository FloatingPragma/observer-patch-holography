"""Independent checks of the finite alias and schedule, with exact integer recurrences."""

from decimal import Decimal, localcontext
import json
from math import isclose

import pytest

from . import alias


def test_period():
    # Ordinary recurrence instead of fast doubling. Check F_n and F_(n+2)
    # for every turn including the last, without evolving huge phases.
    p = alias.phases(48, 850)
    f = p["F_h"]
    m = 12 * f
    a, b = 0, 1
    used = 0
    for n in range(p["n_last"] + 3):
        if n == 48:
            assert a == f == 4807526976
            second = a + b
        if n % p["step"] == 48:
            assert a == f and (a + b) % m == second
            used += 1
        a, b = b, (a + b) % m
    assert used == 850


def test_first_phase_and_error():
    with localcontext() as ctx:
        ctx.prec = 90
        p = alias.phases(48, 850)
        root = Decimal(5).sqrt()
        phi = (1 + root) / 2
        diff = phi**48 / (root * p["F_h"]) - 1
        assert isclose(diff, p["first_error"], rel_tol=1e-12)
        assert isclose(phi**2 * diff, p["second_error"], rel_tol=1e-12)
        # A direct second-turn calculation. Use enough precision to resolve
        # the fractional part of both products.
        ctx.prec = 340
        root = Decimal(5).sqrt()
        phi = (1 + root) / 2
        first = phi**1200 / (root * p["F_h"])
        assert abs(first % 12 - 1) < diff
        assert abs((phi**2 * first) % 12 - phi**2) < phi**2 * diff


def test_every_slot_and_control():
    a = alias.report()
    saved = json.loads((alias.HERE / "alias.json").read_bytes())
    assert a["history"] == saved["history"] and a["tightest_writes"] == [31, 654]
    assert a["signs"] == 18042 and a["ideal_joint_TV"] < 1.30e-14
    assert a["min_gap_eta"] > 27 > a["diameter_eta"]
    active = json.loads((alias.HERE / "history.json").read_bytes())["active"]
    assert a["layer_gaps"] == sum(active["heights"]) + 850
    # h=24 still aliases but fails the route-via-centre sufficient test.
    with pytest.raises(ValueError, match="margin"):
        alias.schedule(active, 24)


def test_variable_wait():
    a = alias.report()
    v = a["variable_control"]
    length = a["phases"]["log_z"]
    assert abs(v["first_log_expm1"] + a["log_s0"]) < 1e-12
    assert abs(v["last_log_expm1"] + a["log_s0"] + 849 * length) < 1e-8
    assert v["last_log10_wait_bounds"][1] < -200000
    with localcontext() as ctx:
        ctx.prec = 70
        root = Decimal(5).sqrt()
        phi = (1 + root) / 2
        s = phi**48 / (root * 4807526976) / (phi ** (Decimal(1152) / 10) - 1)
        w = (1 + 1 / s).ln()
        assert 0 < w < (1152 * phi.ln()) / 10
        assert abs(s * (w.exp() - 1) - 1) < Decimal("1e-60")
