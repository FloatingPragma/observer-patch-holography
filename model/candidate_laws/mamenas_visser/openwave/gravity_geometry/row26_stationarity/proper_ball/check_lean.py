"""Compile the finite receiver/geometry implications against the published G4 theorem."""

import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[6] / "Lean"
libraries = [
    LEAN / ".lake/build/lib/lean",
    *sorted((LEAN / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (LEAN / "lean-toolchain").read_text().strip(),
        "-j1",
        str(HERE / "ProperBall.lean"),
    ],
    cwd=HERE,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries))),
    check=True,
)
print(
    "Ten receiver/geometry implications and the public stationarity theorem verified."
)
