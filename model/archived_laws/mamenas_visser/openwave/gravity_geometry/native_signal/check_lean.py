import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[5] / "Lean"
libs = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
subprocess.run(
    [
        "lean",
        "+" + (root / "lean-toolchain").read_text().strip(),
        "-j1",
        "SignalAndCollar.lean",
    ],
    env={**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libs))},
    cwd=here,
    check=True,
)
print(
    "Lean verified thirteen implications for native reach, source and independent probe responses, and travel at equal service parity."
)
