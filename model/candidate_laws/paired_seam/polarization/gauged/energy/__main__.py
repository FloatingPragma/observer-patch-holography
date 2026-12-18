"""Emit reproducible finite comparisons, including failed controls."""

from dataclasses import asdict
import json

from .....reciprocal_seam_v5.spheres import PINS
from .experiment import calculate
from .law import Repair
from .path import HOMES, wiring
from .spectrum import spectroscopy
from .spheres import comparison
from .spin import transport


def main():
    report = {
        "source": "Paired Seam, local energy interaction. Calculated probabilities.",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "path_level": 1, "path_sha256": PINS["levels"]["1"]["archive"],
        "homes": HOMES, "single_spin_transport": wiring().tolist(),
        "path": [], "changed_exchanges": calculate(control=(7., 8.5, 6.1, 10.15, 11.)),
        "spheres": [comparison(i) for i in range(1, 5)],
    }
    for rule in (Repair(), Repair(branch="global"), Repair(0)):
        path = calculate(rule)
        report["path"].append({"moving": path, "releases": spectroscopy(path),
                               "both_spins": transport(rule)})
    print(json.dumps(report, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
