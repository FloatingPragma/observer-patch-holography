"""Recheck the whole OPH Entropy proof and its measured v5 instance together."""

import subprocess
import tempfile
from pathlib import Path

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body


def run():
    path = Path(__file__).with_name("Register.lean")
    text = "\n\n".join([PRELUDE, body(BRANCH / "Entropy.lean"), body(path)])
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp) / "Test.lean"
        src.write_text(text)
        result = subprocess.run(
            ["lake", "env", "lean", "-DwarningAsError=true", str(src)],
            cwd=LEAN,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )
        print(result.stdout)
        if result.returncode or "sorryAx" in result.stdout:
            raise SystemExit(1)


if __name__ == "__main__":
    run()
