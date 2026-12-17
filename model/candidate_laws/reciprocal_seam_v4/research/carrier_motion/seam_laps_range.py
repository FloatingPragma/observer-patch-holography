"""Conditional forecasts in the reconstructed free field, with no sampled bulk input.

The short square meter alone fixes the four weights. Each receiver counts in balls
of the field ruler. The four directions are preparation choices.
"""

import json
from math import exp, sqrt

from .registration import HERE, digest

SOURCE = HERE / "seam_laps.json"
B = 1024
K = 2**34
RADIUS = 1
AGES = (5, 10)
RAYS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
MEAN = 32


def error(age, width, frequency, radius):
    if age < 0 or not 0 < width < frequency or radius <= 0:
        raise ValueError("Bandwidth")
    x = width / frequency
    spread = sqrt(21 / 2) / (width * radius)
    phase = age * width**2 / (2 * (frequency - width))
    gain = x**2 / (4 * (1 - x))
    outside = (spread + phase + 2 * x + gain) ** 2
    return outside + 2 * gain


def misses(eta, mean):
    # Keep even the runs with multiple counts, ties or no declaration.
    if not 0 <= eta < 1 or mean <= 0:
        raise ValueError("Rate")
    lo = mean * (1 - eta)
    hi = mean * eta
    return min(1, exp(-lo) * (1 + lo + lo**2 / 2) + hi**3 / 6)


def bounds(p, width):
    return [max(0, p - width), min(1, p + width)]


def predict(team, eta, failure):
    result = []
    for x in team["cuts"]:
        # The independent reversal at the hub improves the first bound.
        marginals = [x["hub_check"], *x["predicted"][1:]]
        intervals = [bounds(p, team["radius"] + failure) for p in marginals]
        sign = x["layer_contrast"]
        result.append(
            {
                "four_ray_declarations": intervals,
                "two_ray_positive": bounds(
                    1 - x["hub_check"], team["radius"] + failure
                ),
                "two_ray_unit_input_one_positive": [
                    z / exp(1) for z in bounds(1 - x["hub_check"], team["radius"] + eta)
                ],
                "broad_pulse_velocity": [r / 2 for r in sign],
                "broad_pulse_centre_at_ten": [5 * r for r in sign],
                "common_sign_extra_variance_unit_response": [
                    1 - max(map(abs, sign)) ** 2,
                    1 - (0 if sign[0] <= 0 <= sign[1] else min(map(abs, sign))) ** 2,
                ],
            }
        )
    delta = (
        result[5]["four_ray_declarations"][2][0]
        - result[4]["four_ray_declarations"][2][1]
    )
    if delta <= 0:
        raise ValueError("Cannot distinguish the return mark")
    return {"home": team["home"], "return_separation": delta, "predictions": result}


def make():
    data = json.loads(SOURCE.read_bytes())
    # The envelope vanishes in trace on the edge of the momentum ball.
    # Its weak derivatives are enough for the Plancherel bound.
    assert K / sqrt(3) > B
    margin = 2 * min(AGES) / sqrt(3) - 2 * RADIUS
    assert margin > 0
    eta = error(max(AGES), B, K, RADIUS)
    failure = misses(eta, MEAN)
    teams = [predict(t, eta, failure) for t in data["square_only"]["active"]]
    for x, y in zip(*(t["predictions"] for t in teams), strict=True):
        for a, b in zip(
            x["four_ray_declarations"], y["four_ray_declarations"], strict=True
        ):
            if max(a[0], b[0]) > min(a[1], b[1]):
                raise ValueError("Inconsistent forecasts")
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input_sha256": digest(SOURCE),
        "domain": "Predictions for calibrated coherent counting in the merged planar limit. No observed volume counts.",
        "width": B,
        "frequency": K,
        "smoothing": 1 / (2 * K),
        "directions_times_sqrt_three": list(map(list, RAYS)),
        "ages": list(AGES),
        "radius": RADIUS,
        "unit_weight_loss_bound": eta,
        "mean": MEAN,
        "threshold": 3,
        "wrong_or_missing_bound": failure,
        "centred_singular_value_lower": margin,
        "finite_difference_error_on_success": 2 * RADIUS / (AGES[1] - AGES[0]),
        "teams": teams,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
