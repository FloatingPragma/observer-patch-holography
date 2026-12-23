"""Run the frozen score, its independent calculation and the separate step test."""

import argparse
import json
from pathlib import Path
import numpy as np
from . import independent, orientation, panel, step


def compare(actual, expected):
    if isinstance(expected, dict):
        if set(actual) != set(expected):
            raise ValueError("different results")
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(expected, bool):
        if actual is not expected:
            raise ValueError("different comparison")
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError("different length")
        for a, b in zip(actual, expected, strict=True):
            compare(a, b)
    elif isinstance(expected, str) or isinstance(expected, int):
        if actual != expected:
            raise ValueError("different reading")
    else:
        np.testing.assert_allclose(actual, expected, atol=1.0e-7, rtol=1.0e-8)


def validate(root, part, pins):
    def read():
        return panel.deliveries(root, pins)

    if part == "step":
        return step.measure_step(read())
    if part == "orientation":
        return orientation.evaluate(read(), len(panel.KEYS))
    if part == "independent":
        return {
            name + " " + kind: row.tolist()
            for (name, kind), row in independent.calculate(read()).items()
        }
    raise ValueError(part)


def verify(scores):
    independent.check(
        scores["orientation"],
        {tuple(k.split()): v for k, v in scores["independent"].items()},
    )
    count = scores["step"]["used"] + len(scores["step"]["omitted"])
    if count != len(panel.KEYS) or scores["orientation"]["first"]["n"] != 162 * count:
        raise ValueError("incomplete test")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--receipt", type=Path, default=Path(__file__).with_name("measured.json")
    )
    args = parser.parse_args()
    saved = json.loads(args.receipt.read_bytes())
    result = {
        name: validate(args.root, name, saved["pins"])
        for name in ("orientation", "step", "independent")
    }
    verify(result)
    compare(result, saved["results"])
    print("Both receivers, all matched deliveries and all three calculations agree.")
