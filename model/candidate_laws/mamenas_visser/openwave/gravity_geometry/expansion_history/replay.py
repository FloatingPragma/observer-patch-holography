"""Recompute the acquisitions and deductions without modifying the archived results."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[5] / "Lean"


def verify_lean():
    libraries = [
        LEAN / ".lake/build/lib/lean",
        *sorted((LEAN / ".lake/packages").glob("*/.lake/build/lib/lean")),
    ]
    subprocess.run(
        [
            "lean",
            "+" + (LEAN / "lean-toolchain").read_text().strip(),
            "-j1",
            "ConformalFlight.lean",
        ],
        cwd=HERE,
        env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libraries))},
        check=True,
    )
    print(
        "Lean checked finite signal intervals, radar compatibility, and the native polarization cut.",
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    options = cli.add_mutually_exclusive_group()
    options.add_argument(
        "--portable",
        action="store_true",
        help="Use saved formation records without the USB.",
    )
    options.add_argument("--lean-only", action="store_true")
    args = cli.parse_args()
    if not args.lean_only:
        jobs = (
            []
            if args.portable
            else ["formation.py", "native_emission.py", "slow_sources.py"]
        )
        jobs += [
            "ranging.py",
            "markers.py",
            "waveforms.py",
            "coarse_grain.py",
            "native_paths.py",
            "audit.py",
        ]
        env = {
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }
        for job in jobs:
            subprocess.run([sys.executable, "-B", job], cwd=HERE, env=env, check=True)
    verify_lean()
