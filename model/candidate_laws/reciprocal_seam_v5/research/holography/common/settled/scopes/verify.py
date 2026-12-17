"""Check the ten visible probes with the live decoder and OPH proofs."""

import subprocess
import tempfile
from pathlib import Path

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body
from ..sky.verify_tangent import check_routing


def run():
    check_routing()
    text = "\n\n".join(
        [
            PRELUDE,
            "import Mathlib.Analysis.SpecialFunctions.Log.Deriv",
            body(BRANCH / "Entropy.lean"),
            body(BRANCH / "Tensor.lean"),
            body(BRANCH / "QuantitativeSmallBall.lean"),
            body(Path(__file__).parent.parent / "sky/Tangent.lean"),
            body(Path(__file__).with_name("Window.lean")),
            body(Path(__file__).with_name("Exposure.lean")),
            body(Path(__file__).with_name("Overlap.lean")),
            body(Path(__file__).with_name("Four.lean")),
            body(Path(__file__).parent.parent / "scatter/Modular.lean"),
            body(Path(__file__).parent.parent / "scatter/Split.lean"),
            body(Path(__file__).parent.parent / "inclusion/Journal.lean"),
            body(Path(__file__).parent.parent / "survival/Flux.lean"),
            body(Path(__file__).parent.parent / "survival/Balance.lean"),
            body(Path(__file__).parent.parent / "raytensor/Ray.lean"),
            body(Path(__file__).parent.parent / "raytensor/Units.lean"),
            body(Path(__file__).parent.parent / "raytensor/Local.lean"),
            body(Path(__file__).parent.parent / "raytensor/Triple.lean"),
            body(Path(__file__).parent.parent / "raytensor/Screen.lean"),
            body(Path(__file__).parent.parent / "raytensor/Gap.lean"),
            body(Path(__file__).parent.parent / "raytensor/Completion.lean"),
            body(Path(__file__).parent.parent / "raytensor/cone/Cone.lean"),
            body(Path(__file__).parent.parent / "raytensor/matter/Pole.lean"),
            body(Path(__file__).parent.parent / "raytensor/matter/Reversal.lean"),
            body(Path(__file__).parent.parent / "raytensor/coincidence/Agreement.lean"),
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
