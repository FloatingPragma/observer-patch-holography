"""Reproduce the common-wait exception test."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from ..routes import MANIFEST, require
from .calc import neutral
from .witness import evaluate

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    root = Path(__file__).resolve().parent
    result = dict(
        release="20261203-electric-seams-v1",
        level1_manifest_sha256=MANIFEST,
        previous=sha256((root.parent / "receipt.json").read_bytes()).hexdigest(),
        neutral=neutral(),
        positive=evaluate(2108),
    )
    report = json.dumps(result, indent=1) + "\n"
    dest = root / "receipt.json"
    if args.create:
        with dest.open("x") as f:
            f.write(report)
    else:
        require(dest.read_text() == report, "common wait receipt mismatch")
    print(len(result["neutral"]), result["positive"]["rayleigh"])
