"""Can measured recoil infer a positive rest gap before calibrating SI distance?"""

import argparse
import json
from math import asin, atan2, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .composite_inertia import GUIDES, SHOTS, TIMES, guide_operator, lowest, ramsey

OUT = Path(__file__).with_name("recoil-rest-inversion.json")
SEED = 202612031140
PHASE_RADIUS = asin(sqrt(2) * sqrt(2 * log(2 * 4096 / 0.01) / SHOTS))
GAP_ERROR = PHASE_RADIUS / TIMES[-1]


def around(x, radius):
    return [x - radius, x + radius]


def arithmetic(a, b, fn):
    values = [fn(x, y) for x in a for y in b]
    return [min(values), max(values)]


def measure_momentum(k, rng):
    # Repeated translation of the same labelled cyclic mode. The first
    # labelled phase anchors winding. Counts measure the phase independently
    # of the experiment's energy clock.
    repetitions = tuple(2**j for j in range(19))
    clicks = []
    previous = 0.0
    for n in repetitions:
        draws = rng.binomial(SHOTS, (1 + np.array([cos(n * k), sin(n * k)])) / 2)
        x, y = 2 * draws / SHOTS - 1
        principal = atan2(y, x)
        previous = (
            principal + 2 * pi * round((n * previous - principal) / (2 * pi))
        ) / n
        clicks.append(draws.tolist())
    error = PHASE_RADIUS / repetitions[-1]
    assert abs(previous - k) < error
    return {
        "repetitions": repetitions,
        "xy_brights": clicks,
        "momentum_phase": previous,
        "phase_interval": around(previous, error),
    }


def records(gaps, length, rng):
    rows = []
    for j, energy in enumerate(gaps, start=1):
        measured, clicks = ramsey(energy, rng)
        assert abs(measured - energy) < GAP_ERROR
        rows.append(
            {
                "momentum_index": j,
                "translation": measure_momentum(2 * pi * j / length, rng),
                "kinetic_energy_interval": around(measured, GAP_ERROR),
                "kinetic_xy_brights": clicks,
            }
        )
    return rows


def coefficients(row, representation):
    p = row["translation"]["phase_interval"]
    assert 0 < p[0] < p[1] < pi
    if representation == "lattice":
        p = [2 * sin(k / 2) for k in p]
    square = [x * x for x in p]
    gap = row["kinetic_energy_interval"]
    assert gap[0] > 0
    return (
        [gap[0] ** 2 / square[1], gap[1] ** 2 / square[0]],
        [2 * gap[0] / square[1], 2 * gap[1] / square[0]],
    )


def invert(rows, representation):
    a0, b0 = coefficients(rows[0], representation)
    a1, b1 = coefficients(rows[1], representation)
    da = arithmetic(a1, a0, lambda x, y: x - y)
    db = arithmetic(b0, b1, lambda x, y: x - y)
    if db[0] <= 0 <= db[1]:
        return {
            "rest_gap_bounded_by_training_pair": False,
            "kinetic_channel_ratio_difference": da,
            "recoil_slope_difference": db,
        }
    g = arithmetic(da, db, lambda x, y: x / y)
    c2 = arithmetic(a0, arithmetic(b0, g, lambda x, y: x * y), lambda x, y: x + y)
    comparisons = []
    for held in rows[2:]:
        a, b = coefficients(held, representation)
        reconstruction = arithmetic(
            a, arithmetic(b, g, lambda x, y: x * y), lambda x, y: x + y
        )
        comparisons.append(
            {
                "held_index": held["momentum_index"],
                "c_squared_reconstructed_on_held": reconstruction,
                "covers_training_c_squared": reconstruction[0] <= c2[1]
                and c2[0] <= reconstruction[1],
            }
        )
    return {
        "rest_gap_bounded_by_training_pair": True,
        "inferred_rest_gap": g,
        "inferred_signal_speed_squared": c2,
        "held_tests": comparisons,
    }


def run():
    rng = np.random.default_rng(SEED)
    route = json.loads(GUIDES.read_bytes())["two_booked_guides"][1]
    length = len(route["guide_coordinates"])
    assert length == 30
    panels = {}
    for name, n, odd in (
        ("single", 1, False),
        ("triplet_pair", 2, False),
        ("singlet_pair", 2, True),
    ):
        operator = guide_operator(length, n, odd)
        base = lowest(*operator, length, 0)[0]
        levels = [lowest(*operator, length, j)[0] - base for j in (1, 2, 3, 4, 5, 6)]
        measurements = records(levels, length, rng)
        native = invert(measurements, "translation")
        assert native["inferred_rest_gap"][1] < base
        assert not native["held_tests"][-1]["covers_training_c_squared"]
        # The exact generator makes 2*Delta E/p_lat^2 a constant. Then
        # Delta E^2/p_lat^2 varies with p_lat and cannot be removed by a
        # finite constant G. Check this independently of acquisition noise.
        slopes = [
            e / (2 * sin(pi * j / length)) ** 2 for j, e in enumerate(levels, start=1)
        ]
        assert max(slopes) - min(slopes) < 1e-10
        panels[name] = {
            "observations": measurements,
            "vacant_reference_stationary_gap": base,
            "linear_translation_inference": native,
            "lattice_sine_momentum_inference": invert(measurements, "lattice"),
        }
    # Positive control uses the same observers, counts and withheld settings
    # on a declared comparison dispersion with its gap hidden from the fit.
    g, c = 1.4, 0.83
    control_gaps = [
        sqrt(g * g + (c * 2 * pi * j / length) ** 2) - g for j in (1, 2, 3, 4, 5, 6)
    ]
    control = records(control_gaps, length, rng)
    calibration = invert(control, "translation")
    assert (
        calibration["inferred_rest_gap"][0] <= g <= calibration["inferred_rest_gap"][1]
    )
    assert all(r["covers_training_c_squared"] for r in calibration["held_tests"])
    return {
        "scope": "Commissioned same-source cyclic modes. Independent signed translation and phase acquisitions compare recoil. Momentum is in guide units and the ruler/clock attachment to free inertial field events is not supplied.",
        "birth": route["birth"],
        "guide_ports": length,
        "seed": SEED,
        "simulated_copies_per_quadrature": SHOTS,
        "joint_phase_radius": PHASE_RADIUS,
        "kinetic_exposures": TIMES,
        "native": panels,
        "benchmark_positive_control": {"readings": control, "inference": calibration},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.loads(json.dumps(run(), allow_nan=False))
    if args.verify:
        assert receipt == json.loads(OUT.read_bytes())
        print(
            "Verified independent momentum and kinetic-energy reads, held modes and the mass-shell control."
        )
    else:
        print(json.dumps(receipt, indent=2))
