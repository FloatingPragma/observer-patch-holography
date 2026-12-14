"""Independent radial integrals, clock and angle budgets, and null trajectories."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, acosh, cosh, exp, log, pi, sqrt

import pytest
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from . import turning_light as t
from ...runner import check

DATA = json.loads(t.OUT.read_bytes())
SWEEP = json.loads(t.strength_sweep.OUT.read_bytes())


def test_receipt_and_calibrations():
    check(t.run(), DATA)
    assert all(v is None for k, v in DATA.items() if k.startswith("measured_"))
    assert DATA["full_strength"]["detected_event"] is None
    for mod in (t.interior_stress, t.local_pull, t.same_interior, t.strength_sweep):
        raw = mod.OUT.read_bytes()
        assert sha256(raw).hexdigest() == DATA["inputs"][mod.OUT.name]
        assert json.loads(raw)["source"] == DATA["source"]
    pull = json.loads(t.local_pull.OUT.read_bytes())
    assert DATA["conditional_u"] == pull["conditional_u"]
    limits = DATA["conditional"]
    assert limits["with_integrated_pressure_limits"] == pull["if_annular_bounds_hold"]
    # On [x,2], the m derivative of U/r is at least 1/r².
    delta = F(str(limits["allowed_integral_excess"]))
    assert 2 * delta == F(str(pull["assumed_length_error"]))
    assert delta / (F(2, 3) - F(1, 2)) == F(str(limits["mass_change_through_1p5"]))
    assert delta / (F(4, 7) - F(1, 2)) <= 8 * (2 * delta)


def spatial(u, branch):
    if branch == "flat":
        return log(2)
    if branch in ("matched", "constant"):
        return log(2) / sqrt(1 - 2 * u)
    # Integral of 1/sqrt(x(x-2u)) for both clock laws.
    return 2 * log((sqrt(2) + sqrt(2 - 2 * u)) / (1 + sqrt(1 - 2 * u)))


def test_recover_spatial_moment_and_break_pull():
    u = DATA["synthetic_u"]
    cases = DATA["synthetic"]
    for name, rec in cases.items():
        for key in ("angle_integral", "time_integral"):
            assert abs(rec[key] - spatial(u, name)) < 1e-10
    for name, changed in (("vacuum", "clock_control"), ("matched", "constant")):
        assert cases[name]["grazing_sine"] > cases[changed]["grazing_sine"] == 0.5
    assert cases["vacuum"]["branch_score"] > 0 > cases["clock_control"]["branch_score"]


@pytest.mark.parametrize("branch", ["vacuum", "constant", "matched"])
def test_one_chord_by_areal_radius(branch):
    # Direct radius integration without the optical-coordinate derivatives.
    u = DATA["synthetic_u"]

    def chart(x):
        m, lapse, _ = t.same_interior.annulus(u, branch, x)
        return sqrt(1 - 2 * m / x), lapse

    z = chart(2)[1]
    q, read = t.rays(u, branch)
    assert abs(2 * q - z) < 1e-13
    b = 0.65
    turn = brentq(lambda x: x * z - 2 * b * chart(x)[1], 1, 2, xtol=1e-14)
    assert 1 < turn < 1.75

    def radial(v, time):
        x = turn + v * v
        y, lapse = chart(x)
        sine = 2 * b * lapse / (z * x)
        factor = z / (2 * lapse) if time else sine / x
        return 4 * v * factor / (y * sqrt(1 - sine * sine))

    expected = [
        quad(radial, 0, sqrt(2 - turn), args=(flag,), points=[sqrt(1.75 - turn)])[0]
        for flag in (False, True)
    ]
    assert read(b) == pytest.approx(expected, abs=1e-9, rel=0)


def test_full_flight_time_and_clock_errors():
    q, read = t.rays(0, "flat")
    assert q == 0.5
    for b in (q, 0.71, 0.99):
        # Chord length divided by the outer radius, not half that length.
        assert read(b) == pytest.approx((2 * acos(b), 2 * sqrt(1 - b * b)), abs=1e-12)

    def clock(b):
        return 2 * acos(b), 2 * gain * sqrt(1 - b * b) + delay

    # Unknown clock gain scales the radius. A common uncompensated lag
    # integrates with signed weight d(s/b)/pi to acosh(1/q)/pi.
    for gain, delay in [(2, 0), (1, 0.001), (0.99, -0.001)]:
        measured = t.estimate(q, clock)
        expected = gain + delay * acosh(1 / q) / (pi * log(2))
        assert abs(measured["normalized_radius"] - expected) < 1e-11
    # A missed grazing interval biases both integrals in the same way.
    gain, delay = 1, 0
    biased = t.estimate(q * exp(0.0004), clock)
    assert abs(biased["normalized_radius"] - 1) < 1e-12
    assert abs(biased["angle_integral"] - log(2) + 0.0004) < 1e-12


def test_branch_budget_and_launch_alignment():
    a = DATA["finite_angular_test"]
    bins = a["intervals"]
    width = acosh(1 / 0.49)
    # The monotone sweep spans at most pi. Require the quoted angle
    # tolerance at the TRUE mapped nodes, including launch-setting errors.
    error = width * (1 / (2 * bins) + a["angle_error_per_node"] / pi)
    assert error < a["integral_uncertainty"]
    assert a["log_q_error"] + 0.7 * error < a["score_error_below"]
    for u in (*DATA["conditional_u"], DATA["synthetic_u"]):
        for branch in ("vacuum", "matched", "constant"):
            q = t.same_interior.annulus(u, branch, 2)[1] / 2
            score = log(2 * q) - 0.7 * (spatial(u, branch) - log(2))
            if branch == "vacuum":
                assert score > DATA["conditional"]["vacuum_score_above"]
            else:
                assert score < DATA["conditional"]["both_tension_scores_below"]
            assert abs(score) > a["score_error_below"]
    assert cosh(width) == pytest.approx(1 / 0.49)


def inner_first(radius, sine, rim, mu):
    # Affine energy one in exterior vacuum. Follow inward, then through
    # any simple turn until the first hit at the rim or the outer shell.
    impact2 = (radius * sine) ** 2 / (1 - 2 * mu / radius)

    def ray(_, state):
        r, speed = state
        return speed, impact2 * (r - 3 * mu) / r**4

    def inner(_, state):
        return state[0] - rim

    def outer(_, state):
        return state[0] - radius

    inner.terminal = outer.terminal = True
    inner.direction, outer.direction = -1, 1
    fit = solve_ivp(
        ray,
        (0, 40),
        [radius, -sqrt(1 - sine**2)],
        events=(inner, outer),
        method="DOP853",
        max_step=0.01,  # resolve both rim crossings even at a near-grazing turn
        rtol=1e-10,
        atol=1e-12,
    )
    assert fit.status == 1 and fit.t[-1] > 0.1
    r, speed = fit.y
    assert max(abs(speed**2 + impact2 * (r - 2 * mu) / r**3 - 1)) < 1e-8
    return len(fit.t_events[0]) == 1


def test_full_strength_first_hit():
    cfg = DATA["full_strength"]
    assert cfg["outer_radius_in_flat_radii"] == [1.9, 2.1]
    assert cfg["allowed_sine"] == [0.58, 0.68]
    prior = SWEEP["conditional"]["full_strength_clock"]
    for name, prediction in (("zero", True), ("unit", False)):
        full = SWEEP["synthetic_at_L_1p35"][name]["profiles"][-1]
        assert full["fraction"] == 1
        k, mu = full["k"], full["GM_over_flat_radius"]
        for radius in cfg["outer_radius_in_flat_radii"]:
            for sine in cfg["allowed_sine"]:
                assert inner_first(radius, sine, k, mu) == prediction
        # An out-of-range direction reverses each classifier.
        assert inner_first(2, 0.99 if prediction else 0.15, k, mu) != prediction

    # Limiting corners, using 1 for the largest possible Planck-tick rim.
    strong = prior["zero_mu_above"]
    weak = prior["unit_mu_below"]
    assert inner_first(2.1, 0.68, 0.930, strong)
    assert not inner_first(1.9, 0.58, 1, weak)
    for radius, rim, mu, key in (
        (2.1, 0.930, strong, "zero_threshold_above"),
        (1.9, 1, weak, "unit_threshold_below"),
    ):
        # Bracket the critical direction from the actual events.
        critical = cfg[key]
        assert inner_first(radius, critical - 0.0001, rim, mu)
        assert not inner_first(radius, critical + 0.0001, rim, mu)
