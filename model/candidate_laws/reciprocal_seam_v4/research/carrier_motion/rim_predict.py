"""Predict signed area changes without reading the changed exterior.

Calibrate at the middle region. The other receiver keeps only a
charge-location histogram and the rate of a nonblank interior letter.
The three test questions use a different monitor time from calibration.
"""

import json
from math import log

import numpy as np

from . import registration, rim_boxes

HERE = registration.HERE
DATA = HERE / "rim_blind.json"
SCALE = 10**9
QUESTIONS = {"reed": 2, "ash": 0, "oak": 1}
RATE_ERROR = 2e-5
INSIDE_ERROR = 1e-5


def records():
    law = json.loads((HERE / "rim_control.json").read_bytes())
    boxes = json.loads((HERE / "rim_boxes.json").read_bytes())
    assert law["source"] == boxes["source"]
    earlier, later = np.array(law["probabilities"])
    positions = json.loads((HERE / "rim_positions.json").read_bytes())
    grid = boxes["scans"]
    ref = grid[1]
    basis = np.array(positions["panels"][0]["guide"])
    factors, _, area = rim_boxes.calibration(basis, rim_boxes.SHAPES[1])
    ref_out = (
        np.array(ref["outside_counts_by_orientation"]).mean(axis=0)
        / ref["translations_each"]
    )
    # Calculate the nonblank probability in the other frame conditional
    # on placement. The decoder receives only masked contour names.
    g = np.array(positions["panels"][1]["guide"])
    displacement = (g - g[0]) @ np.array(positions["orthogonal"]).T
    blind = {}
    for key, j in QUESTIONS.items():
        sides = np.array(rim_boxes.SHAPES[j]) / 2
        inside = np.zeros(len(later))
        for i in range(3):
            limits = np.roll(sides, i)
            dims = (limits * rim_boxes.M).astype(int)
            centres = (np.indices(dims).reshape(3, -1).T + 0.5) / rim_boxes.M
            for t, d in enumerate(displacement):
                # Distances from the midplanes expressed in the common axes.
                visible = (np.abs(centres - limits / 2 + d) < limits / 2).all(axis=1)
                inside[t] += visible.mean() / 3
        answer = float(inside @ later)
        blind[key] = {"nonblank_units": round(answer * SCALE)}
    return {
        "scope": "Interior gains at the three masked questions conditional on terminal placement and the grid setting. Equal letter weights. No counts from the changed exterior. The applied survey is specified at the generator.",
        "source": law["source"],
        "scale": SCALE,
        "reference_area": area,
        "reference_outside_by_holder": ref_out.tolist(),
        "reference_outside_rate": float(earlier @ ref_out),
        "exterior_probability_per_area_by_holder": factors.tolist(),
        "later_frequency_units": np.rint(later * SCALE).astype(int).tolist(),
        "later_interior": blind,
        "holder_error": RATE_ERROR,
        "nonblank_error": INSIDE_ERROR,
    }


def decode(record):
    unit = record["scale"]
    z = np.array(record["later_frequency_units"]) / unit
    a = np.array(record["reference_outside_by_holder"])
    slope = np.array(record["exterior_probability_per_area_by_holder"])
    old = record["reference_outside_rate"]
    if min(z) < 0 or abs(sum(z) - 1) > len(z) * record["holder_error"]:
        raise ValueError("Invalid terminal rates")
    p = a @ z
    g = slope @ z
    tol = record["nonblank_error"] + record["holder_error"] * abs(a).sum()
    lo = g - record["holder_error"] * abs(slope).sum()
    hi = 2 * g - lo
    if lo <= 0:
        raise ValueError("No lower bound on displacement")
    answers = {}
    for key, b in record["later_interior"].items():
        s = b["nonblank_units"] / unit
        excess = s + p - 1
        candidates = [d / v for d in (excess - tol, excess + tol) for v in (lo, hi)]
        answers[key] = {
            "interior_nats": s * log(3),
            "excess_nats": float(excess * log(3)),
            "ignoring_change_of_motion_nats": (s + old - 1) * log(3),
            "area_deficit_interval": [float(min(candidates)), float(max(candidates))],
            "predicted_area": float(record["reference_area"] - excess / g),
        }
    return {
        "scope": "2b. Counterfactual at the reference contour using the changed charge histogram. Only the interior colour frequency is read at the unknown contour. Deficit is reference area minus changed area.",
        "source": record["source"],
        "constant_ceiling_nats": log(3),
        "counterfactual_exterior_nats": float(p * log(3)),
        "error_nats": float(tol * log(3)),
        "slope_nats_per_area": float(g * log(3)),
        "forecasts": answers,
    }


def make():
    result = decode(json.loads(DATA.read_bytes()))
    result["input_sha256"] = registration.digest(DATA)
    # Open the independent transverse values only after all forecasts.
    truth = {}
    for key, idx in QUESTIONS.items():
        v, l, a = rim_boxes.geometry(rim_boxes.SHAPES[idx])
        assert (v, l) == (150, 19.5)
        truth[key] = a
        lo, hi = result["forecasts"][key]["area_deficit_interval"]
        assert lo <= 205 - a <= hi
    result["opened_areas"] = truth
    return result


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            records() if "--records" in sys.argv else make(), indent=1, allow_nan=False
        )
    )
