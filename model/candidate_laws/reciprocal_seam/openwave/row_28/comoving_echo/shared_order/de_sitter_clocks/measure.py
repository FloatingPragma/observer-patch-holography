"""Compare positive vacuum rates on four archived histories and a free-clock radar control."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import sympy as sp

from .....row_27.two_light_arrivals import measure as rays
from ..einstein_domain import measure as domain

OUTPUT = Path(__file__).with_name("readings.json")


def log_bounds(value):
    """Enclose log(value) by summing the odd series in (value-1)/(value+1)."""
    assert value > 1
    u = (value - 1) / (value + 1)
    partial = 2 * sum(u**j / j for j in (1, 3, 5))
    return partial, partial + 2 * u**7 / (7 * (1 - u * u))


def clock_control(base):
    # exp(H) is rational. All three preparations use an initial 16-radian
    # prompt radar round trip and an 8-radian interval between emissions.
    if base == 1:
        return {"exp_H": "1", "received_interval_milliradian_bounds": [8000, 8000]}
    h_lo, h_hi = log_bounds(base)
    assert 0 < h_lo < h_hi < Q(1, 288)
    echo = base**-16
    second_launch = base**-8
    # In units with a(0)=1 and c=1, H times one comoving flight distance.
    arm = (1 - echo) / 2
    first, second = 1 - arm, second_launch - arm
    assert 0 < second < first
    # The two reception times satisfy the same one-way null integral.
    assert first - second == 1 - second_launch
    q = first / second
    low, high = log_bounds(q)
    lower = 1000 * low / h_hi
    upper = 1000 * high / h_lo
    bounds = [lower.__floor__(), upper.__ceil__()]
    assert bounds[1] - bounds[0] == 1
    return {"exp_H": str(base), "received_interval_milliradian_bounds": bounds}


def run():
    records = rays.run()
    sample = json.loads(domain.native.SAMPLE.read_bytes())
    flat = domain.run(sample)
    clock = flat["clock_worldline_existence"]
    scale = clock["scale_in_calibrated_phase_units"]
    tick = domain.RANK_UNIT
    last = max(rank for _, rank in records["observer_tips"]) * tick
    budget = scale * (tick - 1)
    upper = max(
        row["maximum_increment"] + row["increment_phase_box_radius"]
        for row in clock["readers"]
    )
    lower = min(
        row["minimum_increment"] - row["increment_phase_box_radius"]
        for row in clock["readers"]
    )
    assert 0 < lower < upper < budget
    assert flat["manifests_sha256"] == records["manifests_sha256"]
    # Flat-sliced FLRW in conformal time. Verify proper-time expansion rate
    # and proper-time acceleration, the two independent curvature components.
    eta, h = sp.symbols("eta h", real=True)
    a = scale / (1 - scale * h * eta)
    assert sp.simplify(a.diff(eta) / a**2 - h) == 0
    assert sp.simplify((a.diff(eta) / a).diff(eta) / a**2 - h**2) == 0
    base = Q(1025, 1024)
    controls = [clock_control(b) for b in (Q(1), base, base**2)]
    assert all(
        left["received_interval_milliradian_bounds"][1]
        < right["received_interval_milliradian_bounds"][0]
        for left, right in zip(controls, controls[1:])
    )
    return dict(
        release=records["release"],
        manifests_sha256=records["manifests_sha256"],
        material_sha256=records["material_sha256"],
        calibration_sha256=clock["calibration_sha256"],
        observer_tips=records["observer_tips"],
        mark_events=records["mark_events"],
        causal_types=records["causal_types"],
        elapsed_intervals=clock["elapsed_intervals"],
        conformal_time_span=str(last),
        initial_metric_scale=scale,
        sufficient_H_upper_bound_exclusive=str(1 / (scale * last)),
        phase_interval_envelope_at_fitted_gains=[lower, upper],
        uniform_proper_time_budget=str(budget),
        matched_free_clock_control=dict(
            first_central_round_trip=16, central_emission_spacing=8, examples=controls
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    result = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(result)
    elif result != OUTPUT.read_text():
        raise SystemExit("Positive-curvature clock comparison changed.")
    print(
        "Verified four histories, 32 intervals, two first light arrivals and three free-clock controls."
    )
