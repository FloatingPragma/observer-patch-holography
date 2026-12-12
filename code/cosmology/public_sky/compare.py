"""Reproduce the numerical tables in the CMB and inflation papers without a network or simulator."""

from argparse import ArgumentParser
import json
import math
from pathlib import Path


import distances
import polarization
import posteriors

HERE = Path(__file__).resolve().parent


def compare():
    return {
        "scope": ("Retrospective comparisons in published flat LCDM fits or with shared standard transfer. "
                  "The measured charge comparison has no calibration to sky power. "
                  "The posterior groups and distance checks overlap."),
        "planck": polarization.analyse(),
        "posteriors": posteriors.analyse(),
        "distance_check": distances.analyse(),
    }


def check(actual, reference, key="root"):
    if isinstance(reference, dict):
        if set(reference) != set(actual):
            raise ValueError(f"Different keys for {key}")
        for k, value in reference.items():
            check(actual[k], value, key + "." + k)
    elif isinstance(reference, list):
        for i, (value, ref) in enumerate(zip(actual, reference, strict=True)):
            check(value, ref, f"{key}[{i}]")
    elif isinstance(reference, float):
        if not math.isclose(actual, reference, rel_tol=5e-9, abs_tol=1e-12 if abs(reference) > 1e-10 else 0):
            raise ValueError(f"Different {key}: {actual} versus {reference}")
    elif actual != reference:
        raise ValueError(f"Different {key}: {actual} versus {reference}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the reference result")
    parser.add_argument("--figures", action="store_true", help="rebuild the two paper figures")
    args = parser.parse_args()
    results = compare()
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(results, indent=2, allow_nan=False, default=lambda x: x.item()) + "\n")
    check(results, json.loads(path.read_text()))
    for label, group in results["posteriors"]["groups"].items():
        p = group["primary"]
        print(f"{label:5s} n_s {p['ns']['mean']:.6f} | omega_Lambda {p['omega_Lambda']['mean']:.6f}"
              f" | common-area ratio {p['product_ratio']['mean']:.5f}")
    if args.figures:
        from figures import render
        render(results)
