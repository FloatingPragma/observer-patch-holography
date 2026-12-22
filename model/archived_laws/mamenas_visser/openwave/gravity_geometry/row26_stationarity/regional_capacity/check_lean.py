"""Compile the finite entropy, gain and fixed-volume implications against RER's Lean build."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
lean = here.parents[6] / "Lean"
libs = [
    lean / ".lake/build/lib/lean",
    *sorted((lean / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (lean / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "RegionalCapacity.lean"),
    ],
    cwd=here,
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
    check=True,
)
print(
    "Verified eight finite implications including the public Theorem 2.1 specialization."
)
