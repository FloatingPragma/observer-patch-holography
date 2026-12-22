"""Use the installed RER toolchain with the checked-in proof source."""

import os
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
lib = here.parents[6] / "Lean"
paths = [
    lib / ".lake/build/lib/lean",
    *sorted((lib / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (lib / "lean-toolchain").read_text().strip(),
        "-j1",
        "RepairStop.lean",
    ],
    cwd=here,
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, paths))},
    check=True,
)
print("Checked the conformity, propagation, count and edge-probability theorems.")
