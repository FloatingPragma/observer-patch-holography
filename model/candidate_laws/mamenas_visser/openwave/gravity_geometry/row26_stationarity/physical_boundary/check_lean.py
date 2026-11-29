"""Compile the boundary-access implications against the public RER stationarity theorem."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
lean = here.parents[6] / "Lean"
deps = [
    lean / ".lake/build/lib/lean",
    *sorted((lean / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (lean / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "Boundary.lean"),
    ],
    cwd=here,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, deps))),
    check=True,
)
print("Seven finite implications and the published stationarity theorem checked.")
