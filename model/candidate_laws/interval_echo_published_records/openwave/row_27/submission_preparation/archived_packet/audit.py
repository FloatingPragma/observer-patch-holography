"""Independent Schwarzschild orbit integration in angle, with the posted mass and ordinary clock anchor."""

import json
from copy import deepcopy
from fractions import Fraction
from math import asin, atan2, pi, sin, sqrt
from pathlib import Path

from headline import compare, optical_reading, beacon

HERE = Path(__file__).resolve().parent


def orbit(mu, s, radius=4):
    # Integrate inward to the first apsis. Time reversal supplies the outgoing leg
    # and the reflected return of the static branch. Time is converted to the
    # stationary emitter's proper time before subtracting the matched chord.
    f = 1 - 2 * mu / radius
    impact = radius * s / sqrt(f)
    initial = (1 / radius, sqrt(1 / impact**2 - f / radius**2), 0.0)

    def derivative(state):
        u, w, _ = state
        return w, 3 * mu * u * u - u, 1 / (impact * u * u * (1 - 2 * mu * u))

    def step(y, h):
        def add(y, k, w):
            return tuple(a + w * b for a, b in zip(y, k, strict=True))

        a = derivative(y)
        b = derivative(add(y, a, h / 2))
        c = derivative(add(y, b, h / 2))
        d = derivative(add(y, c, h))
        return tuple(
            value + h * (first + 2 * second + 2 * third + last) / 6
            for value, first, second, third, last in zip(y, a, b, c, d, strict=True)
        )

    state = initial
    h = 1 / 1024
    for i in range(4096):
        new = step(state, h)
        if new[1] <= 0:
            low, high = 0.0, h
            for _ in range(52):
                mid = (low + high) / 2
                if step(state, mid)[1] > 0:
                    low = mid
                else:
                    high = mid
            t = step(state, (low + high) / 2)[2]
            sweep = 2 * (i * h + (low + high) / 2)
            return sweep + 2 * asin(s) - pi, 4 * t * sqrt(f) - 4 * radius * sin(
                sweep / 2
            )
        state = new
    raise ValueError("No turning orbit on the registered branch")


def audit():
    data = json.loads((HERE / "data/results.json").read_text())
    tick = data["angular_and_time_tick"]
    ordinary = data["ordinary_release_calibration"]
    measured_r = ordinary["ordinary_radius_ticks"] * tick
    theta = atan2(sqrt(2 - measured_r), sqrt(measured_r))
    gain = 16 * (theta + sin(2 * theta) / 2) ** 2 / (1 / 3)
    if not ordinary["gain"][0] <= gain <= ordinary["gain"][1]:
        raise ValueError("Ordinary calibration mismatch")
    worst = 0.0
    for arm, row in data["sources"].items():
        mu = float(Fraction(row["stock"])) * gain
        for shot in row["shots"]:
            actual = optical_reading(shot["reading"], tick)
            predicted = orbit(mu, shot["local_sine"])
            worst = max(
                worst, *(abs(a - p) for a, p in zip(actual, predicted, strict=True))
            )
    if worst >= 1e-8:
        raise ValueError("Independent orbit misses a registered measurement")
    changed = deepcopy(data)
    shot = changed["sources"]["held"]["shots"][0]
    shot["angular_light_control"] = shot["reading"]
    try:
        compare(changed)
    except ValueError as err:
        if "Altered light rule" not in str(err):
            raise
    else:
        raise ValueError("Replacement of the changed-light control went undetected")
    for fault in ("wrong_home", "backwards_clock"):
        mutant = deepcopy(data)
        held = mutant["sources"]["held"]
        if fault == "wrong_home":
            held["shots"][0]["reading"]["echo_address_ticks"] += 100000
        else:
            held["emitted_inner_ticks"].reverse()
            held["received_outer_ticks"].reverse()
        try:
            compare(mutant)
        except ValueError as err:
            expected = "home address" if fault == "wrong_home" else "positive"
            if expected not in str(err):
                raise
        else:
            raise ValueError(f"Failed to detect {fault}")
    clocks = json.loads((HERE / "data/dust-clocks.json").read_text())
    second = beacon(clocks)
    ratios = second["frequency_ratios_8_12"]
    ratio = sqrt((1 - 2 * (19 / 132) / 8) / (1 - 2 * (19 / 132) / 12))
    if max(abs(ratios["forward"] - ratio), abs(ratios["reverse"] - 1 / ratio)) > 3e-6:
        raise ValueError("Unequal-radius beacon frequency mismatch")
    if (
        abs(second["bend_rad"] - 0.08080650) > 2e-8
        or abs(second["excess_return_time"] - 0.50946964) > 4 * second["bin_size"]
    ):
        raise ValueError("Second bearing or return comparison changed")
    return dict(
        ordinary_gain_midpoint=gain,
        six_orbits_max_absolute_discrepancy=worst,
        lost_control_rejected=True,
        beacon_comparisons_checked=True,
        wrong_home_rejected=True,
        backwards_periods_rejected=True,
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
