"""Operate the single-door donor assay on every candidate and the unfunded control."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from probe import data, prepare_witness, read_grant, settle, unpack, working_books
from source import predict

DETECTOR = 7


def assay():
    inputs = HERE / "probes.json"
    probes = json.loads(inputs.read_text())["exposures"]
    case = next(row for row in data(HERE / "books.json.gz") if row["seed"] == 1901)
    near = {int(u): b["near"] for u, b in case["opening"].items()}
    source_options = [None, *sorted(near)]
    start, _ = prepare_witness(1901)
    reports = []
    for ref, probe in zip(case["references"][1:], probes, strict=True):
        base = ref["base"]
        assert base == probe["base"]
        # Read only the 38 reference probe directions and the shared neighbour map.
        doors = {r["site"]: r["reference"]["side"] for r in probe["stations"]}
        predictions = {s: predict(s, doors, near)[0][DETECTOR] for s in source_options}
        readings = []
        for donor in source_options:
            grants = base if donor is None else base + [donor]
            # Independently fork from the same pre-exposure bank each time.
            trial = settle(start, grants)
            if donor is None:
                assert working_books(start, trial) == unpack(
                    case["opening"], ref["reference"]
                )
            observation = read_grant(trial, DETECTOR)
            assert observation["receipt"] is not None
            assert observation["side"] == predictions[donor]
            readings.append(
                dict(donor=donor, forecastSide=predictions[donor], detector=observation)
            )
        held = next(r for r in probe["stations"] if r["site"] == DETECTOR)
        reported = next(r["detector"] for r in readings if r["donor"] == 8)
        assert (
            reported == held["exposed"] and readings[0]["detector"] == held["reference"]
        )
        groups = [
            [r["donor"] for r in readings if r["detector"]["side"] == side]
            for side in range(3)
        ]
        assert groups[reported["side"]] == [8]
        reports.append(
            dict(
                base=base,
                byObservedSide=groups,
                identifiedSide=reported["side"],
                identifiedDonors=groups[reported["side"]],
                arms=readings,
            )
        )
    return dict(
        seed=1901,
        detector=DETECTOR,
        calibrationSHA256=sha256(inputs.read_bytes()).hexdigest(),
        comparisons=reports,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    value = assay()
    raw = json.dumps(value, indent=2) + "\n"
    path = HERE / "source-controls.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    for g in value["comparisons"]:
        print(g["base"], g["identifiedSide"], g["byObservedSide"])
