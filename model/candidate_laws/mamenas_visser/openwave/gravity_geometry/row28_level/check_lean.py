"""Check the level and information inequalities using the project's installed Lean."""

import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
lib = here.parents[5] / "Lean"
paths = [
    lib / ".lake/build/lib/lean",
    *sorted((lib / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
env = {**os.environ, "LEAN_PATH": os.pathsep.join(map(str, paths))}
source = here / "LevelSelection.lean"
subprocess.run(
    ["lean", "+" + (lib / "lean-toolchain").read_text().strip(), "-j1", source.name],
    cwd=here,
    env=env,
    check=True,
)
print("Checked the level-selection and sector-word inequalities.")
