"""Compile the published least-action theorem and this experiment's corollaries."""

from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from os import environ

here = Path(__file__).resolve().parent
law = next(folder for folder in here.parents if folder.name == "level_indexed_repair")
theorem = (
    law
    / "experiments/particle_identification/photon/static_response/target_work/paired_releases/LeastAction.lean"
)
toolchain = (law.parents[2] / "Lean/lean-toolchain").read_text().strip()
with TemporaryDirectory() as output:
    run(
        [
            "lean",
            "+" + toolchain,
            "-o",
            str(Path(output) / "LeastAction.olean"),
            theorem.name,
        ],
        cwd=theorem.parent,
        check=True,
    )
    run(
        ["lean", "+" + toolchain, "LateSource.lean"],
        cwd=here,
        env={**environ, "LEAN_PATH": output},
        check=True,
    )
