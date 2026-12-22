"""Verify the local packet and reproduce its ordinary predictions and held measurements."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def bindings(root, files):
    for path, expected in files.items():
        if sha256((root / path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Digest mismatch for {path}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    receipt = json.loads((HERE / "RECEIPT.json").read_bytes())
    bindings(HERE, receipt["package_sha256"])
    jobs = []
    if args.full:
        bindings(HERE.parents[6], receipt["primary_rer_sha256"])
        # The order reflects the actual registration: each forecast was
        # hashed and shared before the following held acquisitions began.
        jobs.extend(
            [
                ["acquire.py", "ordinary"],
                ["predict.py"],
                ["acquire.py", "held"],
                ["curvature_control.py", "forecast"],
                ["curvature_control.py", "held"],
                ["ring_control.py", "forecast"],
                ["ring_control.py", "held"],
                ["check_lean.py"],
            ]
        )
    jobs.extend([["checks.py"], ["check_curvature.py"], ["check_ring.py"]])
    for program in jobs:
        subprocess.run(
            [sys.executable, "-B", *program],
            cwd=HERE,
            check=True,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
        )
    print("All registered equal-area and equal-curvature checks passed.")


if __name__ == "__main__":
    main()
