"""Rebuild the instrumental predictions, then the observations and sky comparison."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[5] / "Lean"


def check_lean():
    libraries = [
        LEAN / ".lake/build/lib/lean",
        *sorted((LEAN / ".lake/packages").glob("*/.lake/build/lib/lean")),
    ]
    for proof in ("ClockTransfer.lean", "Achromatic.lean"):
        subprocess.run(
            ["lean", "+" + (LEAN / "lean-toolchain").read_text().strip(), "-j1", proof],
            cwd=HERE,
            env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libraries))},
            check=True,
        )
    print(
        "Checked the stopped mode, phase and decay derivatives and both strict spectral stretch theorems in Lean.",
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--lean-only", action="store_true")
    if not cli.parse_args().lean_only:
        env = {
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
        }
        for args in (
            ["predict.py"],
            ["measure.py"],
            ["tags.py"],
            ["shared_lines.py"],
            ["long_train.py"],
            ["environment.py"],
            ["environment.py", "--held"],
            ["common_stretch.py"],
            ["source_geometry.py"],
            ["density_sample.py"],
            ["sky_check.py"],
            ["common_stretch.py", "--sky"],
            ["blue_offset.py"],
            ["source_geometry.py", "--sky"],
            ["environment_example.py"],
            ["density_sample.py", "--sky"],
        ):
            subprocess.run([sys.executable, "-B", *args], cwd=HERE, env=env, check=True)
    check_lean()
