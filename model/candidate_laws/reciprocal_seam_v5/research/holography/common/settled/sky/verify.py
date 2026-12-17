"""Check the upstream OPH entropy definitions and proofs together with Sky."""

import subprocess
import tempfile
from pathlib import Path

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body
from .verify_tangent import check_routing


def run():
    check_routing()
    text = "\n\n".join(
        [
            PRELUDE,
            "import Mathlib.Analysis.SpecialFunctions.Log.Deriv",
            body(BRANCH / "Entropy.lean"),
            body(BRANCH / "Tensor.lean"),
            body(BRANCH / "QuantitativeSmallBall.lean"),
            body(Path(__file__).parent.parent / "skystress/Ward.lean"),
            body(Path(__file__).with_name("Sky.lean")),
            body(Path(__file__).with_name("Response.lean")),
            body(Path(__file__).with_name("Tangent.lean")),
            body(Path(__file__).with_name("Fixed.lean")),
        ]
    )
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
