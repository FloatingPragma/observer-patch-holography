"""Check the local wait lemmas and their composition without leaving build files."""

from pathlib import Path
import os
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN = HERE.parents[5] / "Lean"


def verify():
    with tempfile.TemporaryDirectory() as tmp:
        env = os.environ.copy()
        env["LEAN_PATH"] = tmp + os.pathsep + env.get("LEAN_PATH", "")
        for name in ("Conjugates", "LocalWait", "MonicWait", "AllWait"):
            print("Checking", name, flush=True)
            subprocess.run(
                [
                    "lean",
                    "-j2",
                    "-DwarningAsError=true",
                    "-R",
                    str(HERE),
                    "-o",
                    str(Path(tmp) / (name + ".olean")),
                    str(HERE / (name + ".lean")),
                ],
                cwd=LEAN,
                env=env,
                check=True,
            )


if __name__ == "__main__":
    verify()
