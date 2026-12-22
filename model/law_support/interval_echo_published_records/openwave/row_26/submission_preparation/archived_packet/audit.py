"""Independent cycloid prediction and registration-integrity controls, Python standard library."""

from copy import deepcopy
from fractions import Fraction
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

from headline import compare

HERE = Path(__file__).resolve().parent


def endpoint(radius, tau, mass_length):
    target = tau * sqrt(2 * mass_length / radius**3)
    low, high = 0, pi / 2
    for _ in range(65):
        mid = (low + high) / 2
        if mid + sin(2 * mid) / 2 < target:
            low = mid
        else:
            high = mid
    return radius * cos((low + high) / 2) ** 2


def audit():
    data = json.loads((HERE / "data/radial_release.json").read_text())
    tick, tau = (
        float(Fraction(data["circumference_over_2pi_tick"])),
        float(Fraction(data["duration"])),
    )
    if data["source_stock"] != {"blank": "0", "ordinary": "1/3", "held": "19/33"}:
        raise ValueError("Source tickets differ from the registered preparation")
    worst = 0.0
    for name, source in data["source_stock"].items():
        mu = float(Fraction(source) / 4)
        for row in data["experiments"][name]["radii"]:
            start = row["start_radius_ticks"] * tick
            predicted = endpoint(start, tau, mu)
            for recorded in row["end_radius_ticks_masses_1_3"]:
                worst = max(worst, abs(recorded - predicted / tick))
    if worst > 2:
        raise ValueError(
            "Independent release solution misses an endpoint by more than two tickets"
        )
    altered = deepcopy(data)
    altered["experiments"]["changed_outer_profile"] = altered["experiments"]["held"]
    try:
        compare(altered)
    except ValueError as err:
        if "common-gain" not in str(err):
            raise
    else:
        raise ValueError("Lost changed-profile control")
    altered = deepcopy(data)
    altered["experiments"]["changed_outer_profile"]["radii"][0][
        "end_radius_ticks_masses_1_3"
    ][0] += 1
    try:
        compare(altered)
    except ValueError as err:
        if "inner calibration" not in str(err):
            raise
    else:
        raise ValueError("Lost inner positive control")
    return {
        "analytic_endpoints_checked": 30,
        "largest_absolute_error_in_radius_ticks": worst,
        "masking_changed_profile_rejected": True,
        "mutated_inner_ticket_rejected": True,
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
