"""Check the full OPH decoder with its upstream finite proofs in one module."""

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body

HERE = Path(__file__).resolve().parent


def verify():
    tile = BRANCH / "TileCapacity.lean"
    # TileCapacity's later entropy library needs additional Mathlib modules.
    # Check the declaration we consume verbatim, with the entire proof body.
    src = tile.read_text()
    i = src.index("theorem uniform_word_transfer")
    transfer = (
        "namespace OPH.EinsteinBranch.TileCapacity\n"
        + src[i : src.index("\n\n", i)]
        + "\nend OPH.EinsteinBranch.TileCapacity"
    )
    documents = [
        BRANCH / "Tensor.lean",
        BRANCH / "QuantitativeSmallBall.lean",
        HERE / "Fork.lean",
    ]
    imports = "import Mathlib.Analysis.SpecialFunctions.Log.Deriv"
    text = "\n\n".join([PRELUDE, imports, transfer, *map(body, documents)])
    with TemporaryDirectory() as d:
        p = Path(d) / "Check.lean"
        p.write_text(text)
        r = subprocess.run(
            ["lake", "env", "lean", "-DwarningAsError=true", str(p)],
            cwd=LEAN,
            check=False,
            capture_output=True,
            text=True,
        )
        for line in (r.stdout + r.stderr).splitlines():
            if "depends on axioms" not in line or "V5" in line or "sorryAx" in line:
                print(line)
        if r.returncode or "sorryAx" in r.stdout:
            raise SystemExit(r.returncode or 1)


if __name__ == "__main__":
    verify()
