"""Verify the two OPH implications together with the v5 capacity argument."""

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from ...nesting.transfer.check import BRANCH, LEAN, PRELUDE, body


def verify():
    source = (BRANCH / "StationarityReadout.lean").read_text()
    i = source.index("open scoped Topology in\n/-- Along an admitted two-sided")
    j = source.index("\n/-- A volume-changing", i)
    saturation = (
        "namespace OPH.EinsteinBranch.StationarityReadout\n"
        + source[i:j]
        + "\nend OPH.EinsteinBranch.StationarityReadout"
    )
    parts = [
        PRELUDE,
        "import Mathlib.Analysis.Calculus.LocalExtr.Basic",
        "import Mathlib.Analysis.Calculus.Deriv.Mul",
        saturation,
        body(BRANCH / "Tensor.lean"),
        body(BRANCH / "QuantitativeSmallBall.lean"),
        body(Path(__file__).with_name("Capacity.lean")),
    ]
    with TemporaryDirectory() as d:
        path = Path(d) / "CapacityCheck.lean"
        path.write_text("\n\n".join(parts))
        result = subprocess.run(
            ["lake", "env", "lean", "-DwarningAsError=true", str(path)],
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
    verify()
