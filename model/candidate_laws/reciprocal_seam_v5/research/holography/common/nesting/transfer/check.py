"""Check the finite implication locally with the same proofs and narrower imports."""

import os
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lakefile.lean").is_file())
LEAN = ROOT / "Lean"
BRANCH = LEAN / "ObserverPatchHolography/EinsteinBranch"
PRELUDE = """import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry
"""


def body(path):
    _, text = path.read_text().split("\n\n", 1)
    assert "\nimport " not in text
    return text


def verify():
    # Neither the finite tensor decoder nor the interface uses the independent
    # radial integral from SmallBall. Lean checks every declaration in both files.
    paths = [
        BRANCH / "Tensor.lean",
        BRANCH / "QuantitativeSmallBall.lean",
        HERE / "Return.lean",
    ]
    src = "\n\n".join([PRELUDE, *map(body, paths)])
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "Bundle.lean"
        p.write_text(src)
        result = subprocess.run(
            ["lake", "env", "lean", "-DwarningAsError=true", str(p)],
            cwd=LEAN,
            env=os.environ.copy(),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
        for line in result.stdout.splitlines():
            if "depends on axioms" not in line or "V5" in line or "sorryAx" in line:
                print(line)
        if result.returncode or "sorryAx" in result.stdout:
            raise SystemExit(result.returncode or 1)


if __name__ == "__main__":
    verify()
