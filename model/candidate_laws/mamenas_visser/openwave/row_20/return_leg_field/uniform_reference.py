"""Predict every archived absolute shell voltage from remote-to-home first-passage times."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ..far_field_audit import audit
from ..return_rod.__main__ import grounded_hit


HERE = Path(__file__).resolve().parent
RESULT = HERE / "uniform_reference.json"
FIELD = HERE.parent / "comparison_green" / "results.json"


def predict_from_timer(laplacian, transition, source, age):
    """Use the home offer counter and the original uniform-reference preparation."""
    ports = laplacian.shape[0]
    degree = int(laplacian[source, source])
    factor = 2 * degree * ports
    hitting, relative_error = grounded_hit(laplacian, source, 2 * degree)
    mean_hitting = float(hitting.mean())
    stationary = (mean_hitting - hitting) / factor
    scale = max(1., float(np.max(hitting)))
    timing_error = relative_error * scale / (1 - relative_error)
    # A difference of two means, plus a second application through I-P^age.
    # Allow for forming sums and applying the sparse, nonnegative transition.
    machine_epsilon = np.finfo(float).eps
    voltage_error = (4 * timing_error + 96 * machine_epsilon * scale) / factor
    voltage_error += 2e-12 * (1 + float(np.max(np.abs(stationary))))
    tail = stationary.copy()
    for _ in range(age):
        magnitude = float(np.max(np.abs(tail)))
        if magnitude < 1e-15:
            voltage_error += 2 * magnitude
            break
        voltage_error += 32 * machine_epsilon * magnitude
        tail = transition @ tail
    return stationary - tail, float(voltage_error), mean_hitting


def measure():
    source_bytes = FIELD.read_bytes()
    field = json.loads(source_bytes)
    gains = [audit.measured_gain(lab, "binomial") for lab in field["labs"]]
    boards = []
    for panels in zip(*(lab["boards"] for lab in field["labs"]), strict=True):
        cells = panels[0]["cells"]
        laplacian, transition, _, menu_size = audit.board_matrices(cells)
        raw_center = audit.distance(laplacian, 0)
        for source_key in panels[0]["panels"]:
            source = int(source_key)
            age = panels[0]["ages"]
            assert all(p["cells"] == cells and p["ages"] == age and
                       p["colors_or_single_edges"] == menu_size for p in panels)
            distances = audit.distance(laplacian, source)
            predicted, error, mean_hitting = predict_from_timer(laplacian, transition, source, age)
            reads = [
                audit.source_shells(p["panels"][source_key], raw_center, distances, gain,
                                    age / (2 * menu_size), "binomial")
                for p, gain in zip(panels, gains, strict=True)
            ]
            shells = []
            for radius in range(int(max(distances)) + 1):
                members = distances == radius
                average = float(np.mean(predicted[members]))
                instruments = []
                for lab, bank in zip(field["labs"], reads, strict=True):
                    entry = {"lab_seed": lab["seed"]}
                    for name in ("clock", "sector"):
                        lo, hi = bank[radius][name]
                        entry[name] = {"interval_99": [lo, hi],
                                       "contains_numerical_enclosure":
                                           bool(lo <= average - error and average + error <= hi)}
                    instruments.append(entry)
                shells.append({"radius": radius, "receivers": int(members.sum()),
                               "timer_forecast": average, "readers": instruments})
            boards.append({"cells": cells, "source": source, "ports": len(distances), "age": age,
                           "home_degree": int(laplacian[source, source]),
                           "uniform_start_mean_home_offers": mean_hitting,
                           "absolute_numerical_allowance": error, "shells": shells})
    return {"schema": "oph.mv.row20.uniform-reference-timer.v1",
            "original_counts_sha256": hashlib.sha256(source_bytes).hexdigest(), "boards": boards}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", action="store_true")
    action.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = measure()
    # Serialize well within the quoted numerical enclosure on all four boards.
    def rounded(value):
        if isinstance(value, float):
            return float(f"{value:.12g}")
        if isinstance(value, dict):
            return {k: rounded(v) for k, v in value.items()}
        if isinstance(value, list):
            return [rounded(v) for v in value]
        return value

    output = json.dumps(rounded(result), sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(output)
    elif RESULT.read_text() != output:
        raise SystemExit("Uniform-reference timing forecasts differ from the recorded result")
    else:
        print("Every source-centered shell forecast and its two detector intervals reproduced.")


if __name__ == "__main__":
    main()
