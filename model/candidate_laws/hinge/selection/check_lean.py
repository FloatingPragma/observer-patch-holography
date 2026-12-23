"""From Lean/ run lake env python3 ../model/candidate_laws/hinge/selection/check_lean.py."""

import os
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def check():
    here = Path(__file__).resolve().parent
    with TemporaryDirectory(dir=here) as output:
        env = dict(os.environ)
        env["LEAN_PATH"] = output + os.pathsep + env["LEAN_PATH"]
        for module in ("Facing", "HingeAccess", "Support", "Undo", "Cut", "Projection"):
            source = module + ".lean"
            print(source, flush=True)
            run(["lean", "-o", f"{output}/{module}.olean", source], cwd=here, env=env, check=True)


if __name__ == "__main__":
    check()
