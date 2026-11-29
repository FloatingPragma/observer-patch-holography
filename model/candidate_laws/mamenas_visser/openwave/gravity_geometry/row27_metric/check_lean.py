"""Check the observer-record algebra with the finite Einstein project's toolchain."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[5] / "Lean"
libraries = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (root / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "CausalReadout.lean"),
    ],
    cwd=here,
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libraries))},
    check=True,
)
