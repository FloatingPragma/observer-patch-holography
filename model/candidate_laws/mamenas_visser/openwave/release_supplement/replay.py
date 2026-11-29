"""Verify the supplemental record hashes, calculations, tests and finite proofs."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parent
REPO = OPENWAVE.parents[3]
PACKETS = ("row_03/gap_balance", "row_04/mobile_witness", "row_04/two_readings",
           "row_09/packet_charge", "row_20/return_rod", "row_21/material_front")
PREFIX = "model.candidate_laws.mamenas_visser.openwave."


def verify_files():
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    for line in lines:
        digest, relative = line.split("  ", 1)
        if hashlib.sha256((REPO / relative).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"checksum differs: {relative}")
    print(f"{len(lines)} supplemental files verified", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hashes-only", action="store_true")
    args = parser.parse_args()
    verify_files()
    if args.hashes_only:
        return
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    python = [sys.executable, "-B", "-W", "error"]
    for packet in PACKETS:
        mod = PREFIX + packet.replace("/", ".")
        if packet == "row_04/two_readings":
            mod += ".measure"
        subprocess.run([*python, "-m", mod, "--check"], cwd=REPO, env=env, check=True)
    subprocess.run([*python, "-m", PREFIX + "row_03.gap_balance.optical_pointer", "--check"],
                   cwd=REPO, env=env, check=True)
    subprocess.run([*python, str(OPENWAVE / "row_04/source_history/check.py")],
                   cwd=REPO, env=env, check=True)
    paths = [str(OPENWAVE / row) for row in PACKETS]
    subprocess.run([*python, "-m", "pytest", "-q", *paths], cwd=REPO, env=env, check=True)
    proofs = [OPENWAVE / "row_04/independent_release/ReleaseBound.lean",
              OPENWAVE / "row_20/SourceResponse.lean"]
    for row in PACKETS:
        proofs.extend(sorted((OPENWAVE / row).glob("*.lean")))
    for proof in proofs:
        subprocess.run(["lake", "env", "lean", "-j1", str(proof)], cwd=REPO / "Lean", env=env, check=True)
    print(f"{len(PACKETS)} experiment packets, historical sources and {len(proofs)} Lean files verified")


if __name__ == "__main__":
    main()
