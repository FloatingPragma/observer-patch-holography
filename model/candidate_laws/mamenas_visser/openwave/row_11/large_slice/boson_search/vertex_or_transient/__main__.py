"""Reproduce the signed weak receiver and the held neutral scalar source contrast."""

import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path

from . import transient, weak


def verify(expected, observed, path="receipt"):
    if type(expected) is not type(observed):
        raise ValueError(f"{path} changed type")
    if isinstance(expected, dict):
        if expected.keys() != observed.keys():
            raise ValueError(f"{path} changed fields")
        for key, value in expected.items():
            verify(value, observed[key], f"{path}.{key}")
    elif isinstance(expected, list):
        if len(expected) != len(observed):
            raise ValueError(f"{path} changed length")
        for index, (left, right) in enumerate(zip(expected, observed, strict=True)):
            verify(left, right, f"{path}[{index}]")
    elif isinstance(expected, float):
        if not isclose(expected, observed, rel_tol=1e-11, abs_tol=2e-12):
            raise ValueError(f"{path} differs: {expected} vs {observed}")
    elif expected != observed:
        raise ValueError(f"{path} differs: {expected!r} vs {observed!r}")


def main():
    here = Path(__file__).parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    design = (here / "design.json").read_bytes()
    result = {
        "design_sha256": sha256(design).hexdigest(),
        "weak": weak.test(),
        "scalar": transient.test(json.loads(design)),
    }
    receipt = here / "receipt.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(receipt.read_bytes()), result)
    print(
        json.dumps(
            {
                key: result["scalar"][key]
                for key in (
                    "held_impulses_with_changed_receiver_bank",
                    "held_largest_absolute_scalar_probability_difference",
                    "held_transient",
                    "synthetic_transient",
                )
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
