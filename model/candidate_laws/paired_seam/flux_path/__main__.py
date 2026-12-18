"""Calculate the signed releases, local spectra and counterexamples."""

from dataclasses import asdict
import json

from ...reciprocal_seam_v5.spheres import PINS
from ..cell import weights
from ..conversion import read, trial
from ..sector import Law
from .inference import predict, screening_trial, threshold, zero_field_floor
from .release import booking, release
from .spectrum import detect, probabilities


def main():
    error = 1e-5
    trials = {name: trial(Law(), name, 0.20) for name in weights()}
    estimate = read(trials, error)
    result = {
        "source": "Paired Seam, continuous conversion, calculated probabilities",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "archive_sha256": {k: v["archive"] for k, v in PINS["levels"].items()},
        "absolute_error": error, "local_calibration": trials, "inferred": estimate,
        "colour_edge": threshold(booking(-1), estimate),
        "zero_field_floor": zero_field_floor(estimate),
        "fields": [], "screening": [],
    }
    for field in (-1, 0, 1):
        plan = booking(field)
        clock, withheld = release(plan, 4)
        prediction = predict(plan, clock, estimate, error)
        result["fields"].append({
            "plan": plan, "clock": clock, "predicted_signs": prediction,
            "forward_interval": prediction.bound("forward"), "withheld_signs": withheld,
            "spectrum": detect(plan, probabilities(plan), estimate, error),
        })
    for level in range(1, 5):
        plan = booking(-1, level)
        result["screening"].append({
            "circuit": plan.circuit, "trial_cost": screening_trial(plan, estimate),
        })
    print(json.dumps(result, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
