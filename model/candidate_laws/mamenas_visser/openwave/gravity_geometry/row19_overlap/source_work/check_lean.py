"""Check each finite calorimetry and geometry implication in the native Lean project."""

from pathlib import Path
import os
import subprocess

here = Path(__file__).resolve().parent
lean = next(p / "Lean" for p in here.parents if (p / "Lean/lean-toolchain").is_file())
libraries = [
    lean / ".lake/build/lib/lean",
    *sorted((lean / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (lean / "lean-toolchain").read_text().strip(),
        "-j1",
        str(here / "SourceWork.lean"),
    ],
    cwd=lean,
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libraries))},
    check=True,
)
print("Eleven finite calorimetry and independent ruler lemmas verified.")
