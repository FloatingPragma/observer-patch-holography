"""Replay the complete reference, link, ruler and current comparisons."""

import argparse
from importlib import import_module
import json
from math import isclose
from pathlib import Path

EXPERIMENTS = {
    "02": "row_02.pair_removal_spectroscopy.reservoir_odds",
    "22": "row_22.interacting_link.two_receivers",
    "20": "row_20.independent_rod.material_ruler",
    "24": "row_24.current_coincidence.axial_current",
}


def agrees(stored, replay):
    """Counts and identities are exact; linear algebra permits roundoff."""
    if isinstance(stored, dict):
        return (
            isinstance(replay, dict)
            and stored.keys() == replay.keys()
            and all(agrees(v, replay[k]) for k, v in stored.items())
        )
    if isinstance(stored, list):
        return (
            isinstance(replay, list)
            and len(stored) == len(replay)
            and all(agrees(a, b) for a, b in zip(stored, replay, strict=True))
        )
    if isinstance(stored, float):
        return isinstance(replay, float) and isclose(
            stored, replay, rel_tol=1e-11, abs_tol=2e-12
        )
    return type(stored) is type(replay) and stored == replay


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", choices=EXPERIMENTS)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    experiment = import_module("..." + EXPERIMENTS[args.row], __package__)
    path = Path(experiment.__file__).with_suffix(".json")
    result = experiment.acquire()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif not agrees(json.loads(path.read_text()), result):
        raise ValueError(f"{path.name} differs from its replay")
    print(f"OW-{args.row} verified {path.name}")


if __name__ == "__main__":
    main()
