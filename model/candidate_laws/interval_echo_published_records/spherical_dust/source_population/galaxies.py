"""Test the spatial mean of unconditioned posts against the fixed SPARC outer rings."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from cosmology.rar_deep_regime.finite_halo import tracer_shapes as survey
from model.experiments.interval_echo_clock.publication import SCHEDULE
from .law import traveller_probabilities, joint_counts

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "galaxies.json"


def run(write):
    joint = joint_counts(traveller_probabilities(SCHEDULE, 3))
    ordinary = sum(n * p for (n, _), p in joint.items())
    coincidence = sum(c * p for (_, c), p in joint.items())
    factor = (ordinary + coincidence) / ordinary
    galaxies, geometry = survey.read_catalogue()
    archived = {} if write else json.loads(RECEIPT.read_text())
    answers = {}
    exclusions = Counter()
    totals = Counter()
    for name, rings in galaxies.items():
        nominal = {}
        for width in (2, 5):
            success = []
            for ring in rings:
                gas, disk, bulge = ring.template
                speed2 = factor * (gas + disk / 2 + 7 * bulge / 10)
                lo = max(0, ring.speed - width * ring.error) ** 2
                hi = (ring.speed + width * ring.error) ** 2
                if lo <= speed2 <= hi:
                    success.append(ring.line)
            nominal[str(width)] = success
            totals[f"rings_at_{width}"] += len(success)
            totals[f"galaxies_at_{width}"] += len(success) == len(rings)
        certificates = {}
        for extra in (0, 10):
            rows = survey.constraints(
                rings, "counted_collar", 5, extra, geometry[name], factor
            )
            cert = (
                survey.discover(rows)
                if write
                else archived["galaxies"][name]["envelope"][str(extra)]
            )
            verdict = survey.validate(rows, cert)
            exclusions[str(extra)] += verdict == "excluded"
            certificates[str(extra)] = cert
        answers[name] = {
            "rings": [r.line for r in rings],
            "nominal_passing": nominal,
            "envelope": certificates,
        }
    return {
        "schema": "oph.local-publication-galaxies.v1",
        "source_to_ordinary_by_expectation": str(coincidence / ordinary),
        "total_multiplier": str(factor),
        "table_sha256": {
            k: sha256(survey.INPUTS[k].read_bytes()).hexdigest()
            for k in ("table1.dat", "table2.dat")
        },
        "counts": {
            "galaxies": len(galaxies),
            "rings": sum(map(len, galaxies.values())),
            "nominal_passing": dict(totals),
            "envelope_excluded": dict(exclusions),
        },
        "galaxies": answers,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    arg = parser.parse_args()
    output = run(arg.write)
    if arg.write:
        RECEIPT.write_text(json.dumps(output, indent=2) + "\n")
    elif output != json.loads(RECEIPT.read_text()):
        raise SystemExit("The survey inputs, source forecast or certificates changed")
    print(json.dumps(output["counts"], indent=2))
