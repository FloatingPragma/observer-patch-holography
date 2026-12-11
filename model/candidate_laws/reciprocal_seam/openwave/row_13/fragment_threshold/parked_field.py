"""All electric work readings of the intact inventories and their zero-flux daughters."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import accumulate, combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


@cache
def minimum(colours, lowers):
    sites = set(range(12))
    histogram = Counter()
    best = None
    survey = None
    for c in combinations(range(12), colours):
        for weak in combinations(sorted(sites - set(c)), lowers):
            charges = [1 if i in c else -3 if i in weak else 0 for i in range(12)]
            flux = list(accumulate(charges))
            energy = sum(f * f for f in flux[:-1])
            histogram[energy] += 1
            if best is None or energy < best:
                best = energy
                survey = {
                    "colour_sites": list(c),
                    "lower_sites": list(weak),
                    "facing_prefix_flux_thirds": flux,
                }
    return {
        "placements": sum(histogram.values()),
        "minimum_energy": str(Fraction(best, 18)),
        "minimizers": histogram[best],
        "example": survey,
    }


def acquire():
    native = json.loads((HERE / "native-rays.json").read_bytes())
    plans = {}
    for name, l in [("neutral", 2), ("charged", 1)]:
        joined = minimum(6, l)
        left = minimum(3, 1)
        right = minimum(3, l - 1)
        total = Fraction(left["minimum_energy"]) + Fraction(right["minimum_energy"])
        plans[name] = {
            "whole": joined,
            "left": left,
            "right": right,
            "separated_minimum": str(total),
            "threshold_minus_minimum": str(total - Fraction(joined["minimum_energy"])),
            "threshold_minus_same_trial": str(
                total - Fraction(native["sources"][name]["electric_energy"])
            ),
        }
    return {
        "manifest_sha256": native["manifest_sha256"],
        "release": "20261203-electric-seams-v1",
        "protocol_sha256": sha256((HERE / "FIELD.md").read_bytes()).hexdigest(),
        "sites": 12,
        "sources": plans,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire()
    path = HERE / "parked-field.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_bytes()):
        raise ValueError("Electric breakup comparison differs")
    for name, r in result["sources"].items():
        print(
            name,
            r["whole"]["minimum_energy"],
            r["separated_minimum"],
            r["threshold_minus_minimum"],
            float(Fraction(r["threshold_minus_same_trial"])),
        )
