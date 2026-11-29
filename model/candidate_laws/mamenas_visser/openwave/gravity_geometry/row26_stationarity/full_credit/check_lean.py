"""Compile the source, area and phase implications against the pinned RER toolchain."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
lean = here.parents[6] / "Lean"
libraries = [
    lean / ".lake/build/lib/lean",
    *sorted((lean / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (lean / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "OrdinaryMatter.lean"),
    ],
    cwd=here,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries))),
    check=True,
)
print("Verified nine local implications and the public Einstein tensor theorem.")
