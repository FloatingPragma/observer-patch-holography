import os
from pathlib import Path
import subprocess
from common import HERE, RER

root = RER / "Lean"
tool = (root / "lean-toolchain").read_text().strip()
paths = [
    root / ".lake/build/lib/lean",
    *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
]
env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths)))
for source in (
    RER / "model/candidate_laws/mamenas_visser/openwave/row_03/MaterialClock.lean",
    RER
    / "model/candidate_laws/mamenas_visser/openwave/row_04/uniform_release/SectorHistory.lean",
    HERE / "RecordImplications.lean",
    HERE / "MeasuredPremises.lean",
):
    p = subprocess.run(
        ["lean", "+" + tool, "-j1", str(source)], cwd=HERE, env=env, check=True
    )
    print("Checked", Path(source).name, flush=True)
