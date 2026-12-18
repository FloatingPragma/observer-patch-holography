"""All inputs to the rate reader and all compatible delay windows."""

from dataclasses import asdict
import json

from .....reciprocal_seam_v5.spheres import PINS
from .trial import Schedule, calculate


def main():
    schedule = Schedule()
    radius = 1e-10
    result = {
        "source": "Paired Seam. Finite Born probabilities and conditional forecast bounds.",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "schedule_for_emitter": schedule, "contrast_radius": radius,
        "spheres": [calculate(level, schedule, radius) for level in range(1, 5)],
    }
    print(json.dumps(result, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
