"""Verify the evidence checkout and replay acquisition, using its scientific environment."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ACQUISITIONS = (
    "row_01.record_charge.measure",
    "row_02.common_receiver",
    "row_02.common_receiver.capacity",
    "row_03.within_word",
    "row_04.local_pilots.measure",
    "row_05.face_current.measure",
    "row_06.boundary_doublet.measure",
    "row_07.composite_exchange.measure",
    "electron_review.check",
)


def verify(checkout, python):
    science = json.loads((HERE / "SCIENCE.json").read_bytes())
    bundle = HERE / science["bundle"]
    if sha256(bundle.read_bytes()).hexdigest() != science["bundle_sha256"]:
        raise ValueError("Scientific Git bundle digest changed")
    commit = subprocess.check_output(["git", "-C", str(checkout), "rev-parse", "HEAD"], text=True).strip()
    if commit != science["source_commit"]:
        raise ValueError(f"Expected scientific checkout {science['source_commit']}, found {commit}")
    for name, expected in science["source_files_sha256"].items():
        path = (checkout / name).resolve()
        if not path.is_relative_to(checkout) or sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Scientific input mismatch at {name}")
    print(f"Verified {len(science['source_files_sha256'])} scientific files at {commit}", flush=True)
    env = os.environ | {"PYTHONPATH": "", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
    for acquisition in ACQUISITIONS:
        subprocess.run([python, "-B", "-W", "error", "-m",
                        "model.candidate_laws.mamenas_visser.openwave." + acquisition],
                       cwd=checkout, env=env, check=True)
        print(f"Passed {acquisition}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path, help="detached worktree from the bundle")
    parser.add_argument("--python", default=sys.executable, help="interpreter with the RER scientific dependencies")
    args = parser.parse_args()
    verify(args.checkout.resolve(), os.path.abspath(args.python))
