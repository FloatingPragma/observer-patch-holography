"""Check the finite reconstruction implications with this repository's Lean toolchain."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
lean = next(
    root / "Lean" for root in here.parents if (root / "Lean/lean-toolchain").is_file()
)
dependencies = [
    lean / ".lake/build/lib/lean",
    *sorted((lean / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, dependencies)))
subprocess.run(
    [
        "lean",
        "+" + (lean / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "ExteriorRuler.lean"),
    ],
    cwd=here,
    env=env,
    check=True,
)
print(
    "Lean verified exterior identifiability, score recovery, and the competing ruler implications."
)
