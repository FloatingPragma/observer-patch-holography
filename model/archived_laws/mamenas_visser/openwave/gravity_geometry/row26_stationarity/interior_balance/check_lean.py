"""Compile the finite response theorem against the repository's pinned Lean."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[6] / "Lean"
toolchain = (root / "lean-toolchain").read_text().strip()
libraries = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    ["lean", "+" + toolchain, "-j1", str(here / "InteriorBalance.lean")],
    cwd=here,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries))),
    check=True,
)
print("Verified the bulk pulse ceiling and the signed and two-band generator obstructions.")
