"""Verify the survey comparisons, the finite clock implication and the plot offline."""

import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[6] / "Lean"
env = os.environ | {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}
if __name__ == "__main__":
    for name in (
        "survey_chains.py",
        "readouts.py",
        "horizons.py",
        "supernova_reference.py",
        "acoustic_geometry.py",
        "cmb_reweight.py",
        "figure.py",
    ):
        subprocess.run(
            [sys.executable, "-B", str(HERE / name)], cwd=HERE, env=env, check=True
        )
    libraries = [
        LEAN / ".lake/build/lib/lean",
        *sorted((LEAN / ".lake/packages").glob("*/.lake/build/lib/lean")),
    ]
    env["LEAN_PATH"] = os.pathsep.join(map(str, libraries))
    version = (LEAN / "lean-toolchain").read_text().strip()
    subprocess.run(
        ["lean", "+" + version, "-j1", str(HERE / "ClockComparison.lean")],
        cwd=HERE,
        env=env,
        check=True,
    )
    print("Verified the finite clock comparisons in Lean.")
