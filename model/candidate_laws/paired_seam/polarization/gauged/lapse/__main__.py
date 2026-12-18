"""Report the exact cut calculation separately from the whole-sphere bounds."""

from dataclasses import asdict
import json

from .....reciprocal_seam_v5.spheres import PINS
from .path import compare
from .spheres import compare_sphere


def main():
    report = {
        "source": "Paired Seam, electric-cost response. Finite calculations.",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "path_level": 1, "path_sha256": PINS["levels"]["1"]["archive"],
        "path": [compare(strength) for strength in (0., 1.)],
        "spheres": [compare_sphere(level, strength, held=held)
                    for level in range(1, 5) for held in (False, True) for strength in (0., 1.)],
    }
    print(json.dumps(report, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
