"""Check the finite implications using the pinned OPH Lean environment."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[5] / "Lean"
tool = (root / "lean-toolchain").read_text().strip()
libs = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    ["lean", "+" + tool, "-j1", str(here / "BoundaryStationarity.lean")],
    cwd=here,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
    check=True,
)
print(
    "Finite aperture, angular, area and published Einstein-to-force implications checked."
)
