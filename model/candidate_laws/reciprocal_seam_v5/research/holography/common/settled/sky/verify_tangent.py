"""Compile the finite OPH entropy definitions, then the fixed 19-answer construction."""

import subprocess
import tempfile
from pathlib import Path

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body


def check_routing():
    """Match the running detector to the five groups in Tangent.lean."""
    from .tangent import ROUTER, WORDS

    groups = (
        (4, 8, (1, 8, 0)),
        (2, 8, (8, 0, 0)),
        (3, 2, (2, 0, 0)),
        (4, 1, (0, 0, 8)),
        (6, 1, (1, 0, 0)),
    )
    expected = [(m, *row) for copies, m, row in groups for _ in range(copies)]
    actual = list(zip(WORDS, *ROUTER.tolist(), strict=True))
    if actual != expected:
        raise ValueError("Routing or terminal word counts differ from Tangent.lean")


def run():
    check_routing()
    text = "\n\n".join(
        [
            PRELUDE,
            "import Mathlib.Analysis.SpecialFunctions.Log.Deriv",
            body(BRANCH / "Entropy.lean"),
            body(Path(__file__).with_name("Tangent.lean")),
        ]
    )
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp) / "CheckTangent.lean"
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
