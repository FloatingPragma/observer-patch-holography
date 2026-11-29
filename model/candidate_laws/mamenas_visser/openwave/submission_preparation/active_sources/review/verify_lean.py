"""Compile each full supplemental module and fingerprint the exact source that passed."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]
PHYSICS = HERE.parents[2] / "gravity_geometry"
FILES = [
    "row19_overlap/stress_balance/StressBalance.lean",
    "row26_stationarity/proper_ball/ProperBall.lean",
    "row27_metric/source_rays/SourceRays.lean",
    "row28_level/survey_clocks/SurveyClocks.lean",
    "row28_level/level202_gateway/Level202.lean",
]


def check(name):
    p = PHYSICS / name
    with tempfile.TemporaryDirectory() as folder:
        q = Path(folder) / p.name
        q.write_bytes(p.read_bytes())
        subprocess.run(
            ["lake", "env", "lean", "-j1", str(q)],
            cwd=ROOT / "Lean",
            check=True,
            capture_output=True,
        )
        return dict(
            sha256=sha256(q.read_bytes()).hexdigest(),
            theorems=re.findall(r"^theorem ([^ :{(]+)", q.read_text(), re.M),
        )


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        out = dict(zip(FILES, pool.map(check, FILES)))
    print(json.dumps(out, indent=2))
