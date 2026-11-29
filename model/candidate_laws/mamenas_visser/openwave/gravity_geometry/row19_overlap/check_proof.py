"""Typecheck the local implications against the pinned RER build."""

import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
root = HERE.parents[5] / "Lean"
deps = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
for proof in ("OverlapWork.lean", "SpectralCap.lean"):
    subprocess.run(
        [
            "lean",
            "+" + (root / "lean-toolchain").read_text().strip(),
            "-j1",
            proof,
        ],
        cwd=HERE,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, deps))),
        check=True,
    )
    print("Checked", proof)
