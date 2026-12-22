"""Check the finite spatial balance against the same Lean project as the gravity tower."""

import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5] / "Lean"
paths = [
    ROOT / ".lake/build/lib/lean",
    *sorted((ROOT / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (ROOT / "lean-toolchain").read_text().strip(),
        "-j1",
        str(HERE / "SpatialBalance.lean"),
    ],
    cwd=HERE,
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, paths))},
    check=True,
)
print(
    "Lean checked SpatialBalance and the imported finite Einstein and inward-acceleration implications."
)
