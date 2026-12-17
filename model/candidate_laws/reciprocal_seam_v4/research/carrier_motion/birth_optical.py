"""Optical forecast on the marked release and a test of the bare return.

No optical reading is attributed to a marked stock event. The times of the
marks are determined first. The fixed-width return is a candidate to test.
"""

import json
from math import atan, exp, pi, sqrt

from . import birth_beat as beat
from . import birth_paths as paths
from .registration import digest


def possible_counts(interval, cycle):
    # A positive duration compatible with the first half-turn of the beat.
    a, b = interval
    lo, hi = cycle
    return [i for i in range(1, int(b / lo) + 1) if a <= i * hi and b >= i * lo]


def predict(intervals, cal):
    lo, hi = cal["period_in_modular_units"]
    if [possible_counts(t, (lo, hi)) for t in intervals] != [[1], [1], [2]]:
        raise ValueError("The three elapsed counts are unresolved")
    r = [exp(-2 * pi * x) for x in (hi, lo)]
    # d2 spans two cycles. Select w01=d0 and w12=w01/10^7 for a phase test.
    return {
        "second_over_first": r,
        "third_over_first": [v * v * (1 + v) for v in r],
        "negative_phase_at_reduced_width": [2 * atan(1e7 * v) for v in r],
    }


def direct(prob, r):
    # Candidate dictionary: same aperture, fixed optical resolution,
    # probability equal to the squared modulus of the normalized return.
    err = beat.ERR
    low, high = [sqrt(1 / sqrt(prob[1] + e) - 1) for e in (err, -err)]
    first = (low, high)
    if not (prob[0] >= 1 - err and 0 < low < high):
        raise ValueError("Unresolved gain")
    prediction = [
        (1 + ((1 + x) * z) ** 2) ** (-2)
        for z, x in zip(first[::-1], r[::-1], strict=True)
    ]
    second = [prob[2] - err, prob[2] + err]
    # Every positively oriented time chart obeys monotone decay in this model.
    return {
        "bare": prob,
        "first_in_widths": list(first),
        "predicted_two": prediction,
        "two": second,
        "two_miss": prediction[0] - second[1],
        "three_minus_two_lower": prob[3] - prob[2] - 2 * err,
    }


def make():
    raw = json.loads(beat.INPUT.read_bytes())
    timed = beat.make()
    marked = paths.make()
    if marked["tags"] != timed["panels"][0]["order"][:4]:
        raise ValueError("Unmatched marks")
    panels = []
    for src, clock, local in zip(
        raw["panels"], timed["panels"], marked["clocks"], strict=True
    ):
        forecast = predict([v["common"] for v in local], clock["calibration"])
        bare = [v / raw["digits"] for v in src["calibration"]["bare"][:4]]
        control = direct(bare, forecast["second_over_first"])
        panels.append({"home": clock["home"], "forecast": forecast, "control": control})
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "inputs": {f.name: digest(f) for f in (beat.INPUT, paths.INPUT)},
        "scope": "The forecast assumes the same modular parameter on the optical current and the end clock. The control tests only the bare BC return at one fixed width.",
        "marks": marked["tags"],
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
