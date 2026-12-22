"""Verify the four fixed-volume experiments from their stored observer records."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
CHARGE = HERE.parent / "row19_overlap/equilibrium_charge"
ISOTROPIC = HERE / "ordinary_equilibrium"
POLARIZED = HERE / "conditioned_equilibrium"
ASYMMETRIC = HERE / "equal_area_control"


def require_digest(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Different experiment source or records: {path.name}")


def main():
    manifest = json.loads((HERE / "equilibrium-sources.json").read_bytes())
    for path, expected in manifest["sha256"].items():
        require_digest(ROOT / path, expected)
    for line in (POLARIZED / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        require_digest(POLARIZED / name, digest)
    jobs = [
        (ASYMMETRIC, "replay.py"),
        (ISOTROPIC, "check.py"),
        (POLARIZED, "certificate.py"),
        (POLARIZED, "check.py"),
        (CHARGE, "readouts.py"),
    ]
    for path, program in jobs:
        result = subprocess.run(
            [sys.executable, "-B", program], cwd=path, text=True, capture_output=True
        )
        if result.returncode:
            sys.stderr.write(result.stdout + result.stderr)
            raise SystemExit(result.returncode)
        print(result.stdout.strip().splitlines()[-1], flush=True)


if __name__ == "__main__":
    main()
