"""Check the finite geometry and work implications in the repository's Lean environment."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[6] / "Lean"
libs = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (root / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "EqualArea.lean"),
    ],
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
    cwd=here,
    check=True,
)
print("Eight finite implications and the published saturation theorem checked.")
