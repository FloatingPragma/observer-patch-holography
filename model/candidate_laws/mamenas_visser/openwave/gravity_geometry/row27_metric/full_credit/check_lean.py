"""Check the finite radar implications against the RER Lean toolchain."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = next(p / "Lean" for p in here.parents if (p / "Lean/lean-toolchain").is_file())
dependencies = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (root / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "RadarRecords.lean"),
    ],
    cwd=here,
    check=True,
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, dependencies))},
)
print(
    "Verified public echo, sharp single-deadline bounds and invariance of joint records."
)
