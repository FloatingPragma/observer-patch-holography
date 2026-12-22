"""Pre-data eligibility and power checks using continuous bounds, never held modes."""

from fractions import Fraction
from math import floor, pi, sqrt

from . import finite_source as source, reader, terms


def lower(box):
    return float(box.a) - 2e-15


def upper(box):
    return float(box.b) + 2e-15


def phase_separation(arm):
    iv = source.iv
    a = source.rational(terms.A, iv)
    b = source.rational(arm.link_angle, iv)
    v = iv.sin(a) * iv.sin(b)
    d = a - b
    n, L = arm.dimers, arm.scale
    # tan(tx) <= t tan(x) for 0<=t<=1 gives eta_plus <= 11/12.
    # The negative end has magnitude below .004. Thus F' < n+13.
    h = iv.pi / (n + 13)
    q = source.rational(Fraction(3, 20 * L), iv)
    outer = source.rational(Fraction(19, 20 * L), iv)
    q_max = outer + iv.pi / (n - 1)
    z_max = iv.sin(a) ** 2
    # On [q-h,q] use sin x >= x(1-q_max^2/6).
    # theta(x)^2 <= d^2 + v*x^2/(1-z_max) and x/theta_bound is increasing.
    slope_integral = (
        v
        * (1 - q_max**2 / 6)
        * (q * h - h**2 / 2)
        / iv.sqrt(d**2 + v * q**2 / (1 - z_max))
    )
    return {
        "minimum_temporal_separation_at_enrolled_q": lower(slope_integral),
        "first_eligible_phase_above_gap": lower(source.phase_law(a, b, q) - d),
        "last_eligible_phase_above_gap": upper(source.phase_law(a, b, outer) - d),
        "maximum_eligible_phase": upper(source.phase_law(a, b, outer)),
    }


def geometric_count(length, scale, endpoints):
    # Monotone open-end phase F has derivative >= N-1 everywhere.
    width = endpoints[1] - endpoints[0]
    return floor((length - 1) * width / (pi * scale))


def check():
    arm_bounds = {}
    off = source.off_line_allowance()
    half_step = float(terms.TAG_HALF_WIDTH) / (terms.GRID - 1)
    t = terms.TIMER * half_step / 2
    grid_weight = (1 - t**2 / 6) ** 4 / 4
    assert grid_weight > 0.15
    for arm in terms.arms(False)[1:]:
        distance = phase_separation(arm)
        assert distance["minimum_temporal_separation_at_enrolled_q"] > 3e-5
        assert 0.0002 / arm.scale < distance["first_eligible_phase_above_gap"]
        assert distance["last_eligible_phase_above_gap"] < 0.08 / arm.scale
        eligibility = {
            "geometrically_available_low_with_0.003_margin": geometric_count(
                arm.dimers, arm.scale, (0.153, 0.497)
            ),
            "geometrically_available_outer_with_0.003_margin": geometric_count(
                arm.dimers, arm.scale, (0.753, 0.947)
            ),
            "geometrically_available_low_above_0.33": geometric_count(
                arm.dimers, arm.scale, (0.33, 0.497)
            ),
        }
        assert list(eligibility.values())[0] >= 5 and list(eligibility.values())[1] >= 2
        assert list(eligibility.values())[2] >= 2
        pad = reader.confidence(terms.HELD_SHOTS) + terms.SIGNED_SOURCE_ERROR
        signal = grid_weight / arm.dimers
        # Comparing the measured maximum instead of its true grid point can
        # cost twice the count error. Bound the independent later-time ratio.
        denominator = signal - 4 * pad
        raw_lag_floor = floor(
            pi
            / (2 * (distance["maximum_eligible_phase"] + float(terms.TAG_HALF_WIDTH)))
        )
        radius = sqrt(2) * (4 * pad + 2 * off) / (denominator * raw_lag_floor)
        arm_bounds[arm.key] = dict(
            distance,
            **eligibility,
            geometric_timing_phase_radius_bound=radius,
            macro_frequency_radius_from_timed_phase=radius * arm.scale / 6,
        )
    return {
        "scope": "Predictions from permitted geometry, local programmed angles and concentration arithmetic; no held q roots or record banks evaluated.",
        "signed_count_radius": reader.confidence(terms.HELD_SHOTS),
        "timer_weight_floor_before_uniform_address_average": grid_weight,
        "uniform_off_line_probability_contribution": off,
        "scout_resolution_radians_per_period": 2
        * pi
        / (terms.SCOUT_STEP * terms.SCOUT_STEPS),
        "arms": arm_bounds,
    }
