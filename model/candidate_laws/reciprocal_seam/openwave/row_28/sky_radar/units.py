"""Compare the two echo hypotheses and the dimensionless screen forecast."""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def comparison():
    sky, witness, clocks = [
        json.loads((HERE / filename).read_text())
        for filename in (
            "receipt.json",
            "witnesses.json",
            "../comoving_echo/results.json",
        )
    ]
    case = "level202-r3000"
    hand = clocks["runs"][case]["phase_reductions"][1]
    path = witness["observations"][case][1]
    test = sky["observations"][case]["panels"][1]
    duty = hand["pulses_per_appointment"]
    if duty != path["duty"] or duty != test["pulses"] or duty != 2:
        raise ValueError("Mismatched clock duties")
    trial = path["feasible_grid_numerator"] / witness["grid_denominator"]
    ceiling = test["strongest"]["excludes_from"]
    if path["excluded_grid_numerator"] != round(ceiling * witness["grid_denominator"]):
        raise ValueError("Incompatible rate grid")
    raw = hand["expanding_vacuum_branch"]["nonnegative_h_per_clock_radian"]
    shared = [h * duty for h in raw]
    span = hand["first_to_last_launch_phase_radians"] / duty
    angle = clocks["phase_error_radians"]
    trend = math.expm1(trial * (span - 2 * angle / duty))
    growth = hand["relative_scale_growth_upper"]
    if not 0 == shared[0] < shared[1] < trial < ceiling or not growth < trend:
        raise ValueError("Recheck interpretation")
    c = 299792458
    lp = 1.616255e-35
    area = 20 * 4**202 * 1.6309682414 * lp**2
    rate = c * math.sqrt(4 * math.pi / area)
    phase = math.pi * (5 - math.sqrt(5)) / 12
    direct = json.loads((HERE / "angular/readings.json").read_text())
    timing = direct["levels"][case]["panels"][1]
    angular = timing["angular"]["exclude_from"]
    comoving = timing["comoving_angular"]["exclude_from"]
    if (
        timing["duty"] != duty
        or timing["previous"]["exclude_from"] != ceiling
        or timing["old_example"]["rate"] != trial
        or not 0 < comoving < angular < trial
    ):
        raise ValueError("Different angle and clock reductions")
    # First-to-last launch span, including both independently movable endpoints.
    pad = 2 * direct["raw_angular_pad"] / duty
    return dict(
        direct_angular_test=dict(
            unit="inverse single-duty phase radian",
            sampling="simultaneous 99% on the independent counter model",
            free_excluded_from=angular,
            comoving_excluded_from=comoving,
            trial_rate=trial,
            trial_excluded_on_both=trial >= max(angular, comoving),
            flat_duration_witness=timing["flat_duration"],
            comoving_fractional_growth_upper=math.expm1(comoving * (span + pad)),
            trial_comoving_fractional_growth_lower=math.expm1(trial * (span - pad)),
            screen_forecast_requires_years_per_radian_below_free=angular
            / rate
            / 31557600,
            screen_forecast_requires_years_per_radian_below_comoving=comoving
            / rate
            / 31557600,
            forecast_growth_upper_if_pulse_is_planck_time=math.expm1(
                rate * lp / c * (span + pad) / phase
            ),
        ),
        legacy_interval_scope="The following echo example and bounds use the wider coordinate errors only.",
        echo_unit="inverse single-duty phase radian",
        oblique_compatible_example=trial,
        free_excluded_from=ceiling,
        comoving_compatible_interval=shared,
        comoving_fractional_growth_upper=growth,
        hypothetical_fractional_growth_lower_if_example_comoving=trend,
        conditional_screen_lambda_per_square_metre=12 * math.pi / area,
        conditional_screen_h_per_second=rate,
        conditional_screen_h_km_s_Mpc=rate * 3.0856775814913673e19,
        required_seconds_per_radian_for_example=trial / rate,
        required_julian_years_per_radian_for_example=trial / rate / 31557600,
        reference_radians_per_pulse=phase,
        conditional_screen_per_radian_if_pulse_is_planck_time=rate * lp / c / phase,
    )


if __name__ == "__main__":
    print(json.dumps(comparison(), indent=2))
