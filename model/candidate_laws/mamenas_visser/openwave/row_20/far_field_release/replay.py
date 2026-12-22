"""Verify the source-centering correction and the OW-20 clock and field studies."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ROW = HERE.parent
ROOT = ROW.parents[4]
MODULE = "model.candidate_laws.mamenas_visser.openwave.row_20."
ACQUISITIONS = (
    ("far_field_audit.audit", ("--check",)),
    ("return_leg_field", ("--check",)),
    ("return_leg_field.uniform_reference", ("--check",)),
    ("return_leg_field.trajectories", ()),
    ("ranged_field", ("--check",)),
    ("ranged_field.exterior", ("--check",)),
    ("ranged_field.boundary", ("--check",)),
    ("clock_return_field", ("--check",)),
    ("clock_return_field.spherical", ()),
    ("three_guides", ("--check",)),
    ("three_guides.review_trajectories", ("--check",)),
)
PROOFS = (
    "SourceResponse.lean",
    "charge_transfer/ChargeTransfer.lean",
    "comparison_green/ComparisonGreen.lean",
    "return_rod/ReturnRod.lean",
    "return_leg_field/ReturnLeg.lean",
    "ranged_field/RangedField.lean",
    "clock_return_field/ClockReturnField.lean",
    "three_guides/VisitPotential.lean",
)


def verify_manifest():
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    for line in lines:
        expected, name = line.split("  ", 1)
        measured = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if measured != expected:
            raise SystemExit(f"SHA-256 mismatch for {name}: expected {expected}, got {measured}")
    print(f"Verified {len(lines)} study files and inherited inputs.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hashes-only", action="store_true", help="verify files and stop")
    args = parser.parse_args()
    verify_manifest()
    if args.hashes_only:
        return

    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    python = [sys.executable, "-B", "-W", "error", "-m"]

    def verify_acquisition(acquisition):
        module, options = acquisition
        subprocess.run([*python, MODULE + module, *options], cwd=ROOT, env=env, check=True)
        print(f"Reproduced {module}", flush=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        for _ in pool.map(verify_acquisition, ACQUISITIONS):
            pass

    subprocess.run([*python, "pytest", "-q", "-p", "no:cacheprovider", str(ROW)],
                   cwd=ROOT, env=env, check=True)
    for name in PROOFS:
        subprocess.run(["lake", "env", "lean", "-j1", "-DwarningAsError=true", str(ROW / name)],
                       cwd=ROOT / "Lean", env=env, check=True)
        print(f"Lean checked {name}", flush=True)


if __name__ == "__main__":
    main()
