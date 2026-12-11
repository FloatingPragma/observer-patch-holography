"""Remove the redundant neutral tag and compare the same detector across path widths."""

import argparse
from hashlib import sha256
import json

from .free_fragments import ground, HERE, profile, require, spectator_identity


def interval(width, shape, lower, upper):
    return ground(width, shape, lower, upper, 1)["certified_energy_1e4"]


def acquire():
    survey = json.loads((profile.rings.HERE / "closed-enrollment.json").read_bytes())
    require(survey["manifest_sha256"] == profile.rings.MANIFEST, "Different enrollment")
    data = {}
    for width in (8, 9, 10):
        for source, weak in [("neutral", 2), ("charged", 1)]:
            whole = interval(width, (2, 2, 2), weak, 0)
            fragments = {}
            for sector, shape in [("singlets", (1, 1, 1)), ("octets", (2, 1))]:
                left = interval(width, shape, 1, 0)
                right = interval(width, shape, weak - 1, 0)
                fragments[sector] = [x + y for x, y in zip(left, right)]
            least = [min(v[k] for v in fragments.values()) for k in (0, 1)]
            data[f"{source}_{width}"] = {
                "complete": whole,
                "free_fragments": fragments,
                "lowest_fragment_minus_complete_1e4": [least[0] - whole[1], least[1] - whole[0]],
            }
    identity = spectator_identity()
    coupled = json.loads((HERE / "free-fragments.json").read_bytes())
    pair = coupled["sources"]["charged"]["complete"]["computed_fixed_pair_probability_millionths"]
    return {
        "release": coupled["release"],
        "manifest_sha256": profile.rings.MANIFEST,
        "protocol_sha256": sha256((HERE / "CORE.md").read_bytes()).hexdigest(),
        "unit": "1/10000 exchange energy",
        "sources": data,
        "tag_homes_per_charged_core": identity["tag_homes_per_daughter"],
        "ten_site_charged_core_pair_probability_millionths": pair,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire()
    path = HERE / "minimal-cores.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(path.read_bytes()), "Minimal core receipt differs")
    for name, row in result["sources"].items():
        print(name, row["lowest_fragment_minus_complete_1e4"])
