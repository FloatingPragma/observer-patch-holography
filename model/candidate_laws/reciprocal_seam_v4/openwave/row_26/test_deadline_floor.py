"""Shoot finite perturbed rays with the time budget fixed in Middle's own units."""

from hashlib import sha256
from math import atanh, sin, sqrt
import json

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import deadline_floor as d


def shoot(radius, impact, epsilon):
    w = d.MID
    left, right = sorted((w, radius))

    def lapse2(y):
        return (1 - w * w) * F(y) / F(w)

    def F(y):
        return 1 - y * y - 2 * epsilon / y

    # Exact half deadline on the blank ray. Test a sign error in the
    # changing emitter lapse by retaining the entire driven lapse.
    def chi(y):
        return atanh(sqrt(y * y - impact * impact * (1 - y * y)))

    deadline = chi(right) - chi(left)

    def speed(y, a):
        return sqrt(1 - a * a * lapse2(y) / y**2)

    def flight(a):
        return quad(
            lambda y: 1 / sqrt(F(y) * lapse2(y)) / speed(y, a),
            left,
            right,
            epsabs=1e-13,
        )[0]

    if flight(0) >= deadline:
        return 0.0
    a = brentq(lambda x: flight(x) - deadline, 0.0, 0.22, xtol=1e-15)
    angle = quad(
        lambda y: a * sqrt(lapse2(y) / F(y)) / (y * y * speed(y, a)), left, right
    )[0]
    return sin(angle / 2) ** 2


@pytest.mark.parametrize("r", d.RIMS)
def test_actual_vacuum_delays_and_order_of_limits(r):
    for a in d.IMPACTS:
        trial = d.response(r, a)
        assert abs(shoot(r, a, 0) - trial["blank_yes"]) < 1e-14
        assert 2 * trial["half_deadline"] < 0.322
        eps = min(1e-6, trial["half_slack"] / 8)
        slope = (shoot(r, a, eps) - shoot(r, a, -eps)) / (2 * eps)
        assert abs(slope - trial["yes_derivative"]) < 5e-8
    with pytest.raises(ValueError):
        d.response(r, 0.0)
    assert shoot(r, 0, 1e-8) == 0
    at = d.front(r)
    assert at["right_slope_on_exact_radial_deadline"] == 0
    J, P = d.gate.slopes(r, lambda x: 1, lambda x: -d.gate.cost(x))
    assert abs(at["radial_time_slope"] - J) < 1e-12
    assert d.response(r, 1 / 8)["yes_derivative"] == pytest.approx(P, abs=1e-13)
    A = abs(1 / r - 1 / d.MID)
    assert at["limit_of_deadline_slopes_from_above"] == pytest.approx(-A * J / 2)
    assert abs(slope + A * J / 2) < 2e-7
    assert trial["blank_yes"] / a**2 == pytest.approx((A / 2) ** 2, rel=5e-6)


def test_collective_ceiling_and_record():
    data = json.loads(d.OUT.read_bytes())
    assert data["pilot_sha256"] == sha256(d.weight.s.OUT.read_bytes()).hexdigest()
    assert all(
        left == pytest.approx(right, abs=1e-12)
        for left, right in zip(data["fronts"], d.report()["fronts"], strict=True)
    )
    b = d.weight.limiting_norm(order=120)
    assert b == pytest.approx(data["norm_squared"], abs=1e-9)
    for row in data["settings"]:
        r, a = row["radius"], row["impact"]
        obs = d.response(r, a)
        assert obs == pytest.approx({k: row[k] for k in obs}, abs=2e-13)
        w, n = row["requirements"]
        assert n["minimum_eta"] == pytest.approx(2 * w["minimum_eta"])
        assert w["minimum_eta"] < w["minimum_eta_if_packet_count_preserved"]
        p0 = row["blank_yes"]
        for part in (w, n):
            y = d.costs(obs, part["width"], b)
            assert y == pytest.approx(part, rel=1e-8, abs=2e-10)
            assert part["eta_times_required_drop"] / part[
                "minimum_eta"
            ] == pytest.approx(b * (p0 + sqrt(2 * p0 * (1 - p0))), rel=1e-8)
    assert data["settings"][0]["requirements"][0]["minimum_eta"] > 68.78
    assert data["settings"][4]["requirements"][0]["minimum_eta"] > 19908


def test_independent_copy_lower_limit():
    # Invert the p-constrained bound and verify its tight value in Fock space.
    import numpy as np

    p = 0.008
    for n in (1, 2, 17, 1234):
        # In the span of the common blank and the normalized sum of n
        # orthogonal two-packet vectors, all single-packet terms are absent.
        tangent = np.array([[-n, sqrt(n / 2)], [sqrt(n / 2), 0.0]])
        projector = np.array([sqrt(p), -sqrt(1 - p)])
        loss = -projector @ tangent @ projector
        assert d.copy_floor(p, loss, 1) == pytest.approx(n)
        assert d.copy_floor(p, loss / 2, 1) < n
    rec = json.loads(d.OUT.read_bytes())["settings"]
    assert rec[0]["requirements"][0]["copies_lower_bound_at_unit_test_gain"] > 500
    assert rec[4]["requirements"][0]["copies_lower_bound_at_unit_test_gain"] > 5e7
