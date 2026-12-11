"""Distinguish a fractional link field from a fractional constituent using only whole weak transfers."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path


from ...row_13.released_field.complete_sphere import Meter, enrollment
from ..closed_components.measure import MANIFESTS, require
from .measure import HERE


def run(archive):
    graph = enrollment(archive)
    meter = Meter(graph)
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    counts = Counter({"sharp_link_magnitudes_of_one_third": 0})
    third_example = None
    closest = None
    for donor in graph:
        for receiver in graph:
            if donor == receiver:
                continue
            counts["balanced_whole_unit_transfers"] += 1
            potential = meter.exact[:, donor] - meter.exact[:, receiver]
            f = [potential[a] - potential[b] for a, b in edges]
            div = [0] * len(graph)
            for (a, b), x in zip(edges, f, strict=True):
                div[a] += x
                div[b] -= x
            expected = [
                meter.den * (int(a == donor) - int(a == receiver)) for a in graph
            ]
            require(div == expected, "Whole boundary disagrees with weak custody")
            counts["complete_one_owner_cuts"] += len(div)
            counts["fractional_complete_one_owner_cuts"] += sum(
                x % meter.den != 0 for x in div
            )
            for (a, b), x in zip(edges, f, strict=True):
                if 3 * abs(x) == meter.den:
                    counts["sharp_link_magnitudes_of_one_third"] += 1
                    if third_example is None or (
                        donor not in (a, b)
                        and receiver not in (a, b)
                        and not third_example["both_ends_without_source"]
                    ):
                        third_example = {
                            "whole_positive_change": donor,
                            "whole_negative_change": receiver,
                            "oriented_seam": [a, b],
                            "seam_flux": str(Fraction(x, meter.den)),
                            "full_end_charges": [
                                str(Fraction(div[a], meter.den)),
                                str(Fraction(div[b], meter.den)),
                            ],
                            "both_ends_without_source": donor not in (a, b)
                            and receiver not in (a, b),
                        }
            if graph.degree(donor) == 3:
                triple = [potential[donor] - potential[b] for b in sorted(graph[donor])]
                delta = max(abs(3 * x - meter.den) for x in triple)
                counts["whole_sources_with_exactly_three_equal_arms"] += int(delta == 0)
                data = (delta, donor, receiver, triple)
                if closest is None or data < closest:
                    closest = data
    delta, donor, receiver, triple = closest
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": MANIFESTS["level1"],
        "counts": dict(counts),
        "exact_third_example": third_example,
        "closest_three_arm_split": {
            "whole_positive_change": donor,
            "whole_negative_change": receiver,
            "peers": sorted(graph[donor]),
            "flux_in_whole_units": [str(Fraction(x, meter.den)) for x in triple],
            "max_deviation_from_one_third": str(Fraction(delta, 3 * meter.den)),
        },
        "symmetric_apparatus_control": {
            "shorted_equal_return_pins": 3,
            "branches": ["1/3"] * 3,
            "two_return_pins": ["1/2"] * 2,
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", required=True, type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run(args.archive)
    path = HERE / "weak-field.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(path.read_bytes()), "Weak field differs")
    print(data["counts"], data["exact_third_example"], data["closest_three_arm_split"])
